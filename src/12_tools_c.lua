-- ===================== TOOLS (part C) =====================
-- linear coefficient extraction from difference/differential equation side
-- returns {Y = poly, X = poly} in v (CT: jω power, DT: q = e^{-jΩ} power)
local function deSide(node, dt, env)
  local k = node.k
  local function zero() return {Y = pconst(0), X = pconst(0)} end
  local function addp(a, b) return {Y = padd(a.Y, b.Y), X = padd(a.X, b.X)} end
  local function scl(a, c) return {Y = pscale(a.Y, c), X = pscale(a.X, c)} end
  local function mono(which, pw)
    local p = {n = pw}; for i = 0, pw do p[i] = ZERO end; p[pw] = ONE
    local r = zero(); r[which] = p; return r
  end
  if k == "add" then return addp(deSide(node.a, dt, env), deSide(node.b, dt, env)) end
  if k == "sub" then return addp(deSide(node.a, dt, env), scl(deSide(node.b, dt, env), -1)) end
  if k == "neg" then return scl(deSide(node.a, dt, env), -1) end
  if k == "mul" then
    local ca = isconst(node.a, dt and "n" or "t", env)
    if ca and not contains(node.a, function(n) return n.k == "call" or (n.k == "var" and (n.name:match("^[xy]'*$"))) end) then return scl(deSide(node.b, dt, env), ca) end
    local cb = isconst(node.b, dt and "n" or "t", env)
    if cb and not contains(node.b, function(n) return n.k == "call" or (n.k == "var" and (n.name:match("^[xy]'*$"))) end) then return scl(deSide(node.a, dt, env), cb) end
    error("equation must be linear with constant coefficients", 0)
  end
  if k == "div" then
    local cb = isconst(node.b, dt and "n" or "t", env)
    if cb then return scl(deSide(node.a, dt, env), ONE / cb) end
    error("bad division", 0)
  end
  if k == "var" then
    local base = node.name:gsub("'+$", "")
    local pr = #node.name - #base
    if base == "y" then return mono("Y", pr) end
    if base == "x" then return mono("X", pr) end
    local v = evalN(node, env)
    error("unexpected term " .. node.name, 0)
  end
  if k == "call" then
    if node.name == "der" or node.name == "der2" then
      local inner = deSide(node.args[1], dt, env)
      local ord = (node.name == "der") and 1 or 2
      local sh = {n = ord}; for i = 0, ord do sh[i] = ZERO end; sh[ord] = ONE
      return {Y = pmul(inner.Y, sh), X = pmul(inner.X, sh)}
    end
    if node.name == "y" or node.name == "x" then
      local which = (node.name == "y") and "Y" or "X"
      if dt then
        local a, b = linearOf(node.args[1], "n", env)
        if not a or abs(a.re - 1) > 1e-9 then error("use y[n-k] / x[n-k]", 0) end
        local d = -round(b.re)
        if d + 20 < 0 then error("advance too large", 0) end
        return mono(which, d + 20)   -- offset by 20 so advances (x[n+1]) fit; removed later
      else
        return mono(which, 0)
      end
    end
  end
  if k == "num" then
    if isz(node.v) then return zero() end
  end
  error("cannot read equation term: " .. tostr(node), 0)
end

-- real/imag parts of polynomial evaluated on the unit circle / jω axis, as strings in w
local function reImPoly(p, dt)
  local re, im = {}, {}
  p = ptrim(p)
  for k = 0, p.n do
    local c = p[k]
    if cabs(c) > 1e-12 then
      if dt then
        -- c e^{-jkΩ} = c cos(kΩ) - j c sin(kΩ)   (c real assumed)
        if k == 0 then re[#re + 1] = fmtC(c)
        else
          local arg = (k == 1) and "Ω" or (k .. "Ω")
          re[#re + 1] = cmul(c, "cos(" .. arg .. ")")
          im[#im + 1] = cmul(-c, "sin(" .. arg .. ")")
        end
      else
        -- c (jω)^k = c j^k ω^k
        local jk = cpow(J, k) * c
        local wk = (k == 0) and "" or ((k == 1) and "ω" or ("ω^" .. k))
        if abs(jk.re) > 1e-12 then re[#re + 1] = cmul(cx(jk.re), wk == "" and "1" or wk) end
        if abs(jk.im) > 1e-12 then im[#im + 1] = cmul(cx(jk.im), wk == "" and "1" or wk) end
      end
    end
  end
  return joinsum(re), joinsum(im)
end
local function magPhase(out, Hterms, dt)
  out:h("Magnitude and phase")
  local f = function(w) if dt then return dtEval(Hterms, w) end return ftEval(Hterms, cx(0, w)) end
  if not dt then
    local g = combineFT(Hterms)
    if #g == 1 then
      local Nn, Dd = g[1].N, g[1].D
      local nr, ni = reImPoly(Nn, false)
      local dr, di = reImPoly(Dd, false)
      out:t("Put jω in: numerator = (" .. nr .. ") + j(" .. ni .. ")")
      out:t("           denominator = (" .. dr .. ") + j(" .. di .. ")")
      out:t("|H(jω)| = √[(" .. nr .. ")² + (" .. ni .. ")²] / √[(" .. dr .. ")² + (" .. di .. ")²]")
      out:t("∠H(jω) = atan2(" .. ni .. ", " .. nr .. ") - atan2(" .. di .. ", " .. dr .. ")" .. ((abs(g[1].d) > 1e-12) and (" - " .. fmtR(g[1].d) .. "ω") or ""))
    else
      local pure = true
      for _, t in ipairs(Hterms) do if t.m ~= 0 then pure = false end end
      if pure then
        local re, im = {}, {}
        for _, t in ipairs(Hterms) do
          if abs(t.d) < 1e-12 then re[#re + 1] = fmtC(t.c)
          else
            local a = expoArg(t.d, "ω")
            re[#re + 1] = cmul(t.c, "cos(" .. a .. ")"); im[#im + 1] = cmul(-t.c, "sin(" .. a .. ")")
          end
        end
        out:t("Use e^(-jωt0) = cos(ωt0) - j sin(ωt0):")
        out:t("  H = (" .. joinsum(re) .. ") + j(" .. joinsum(im) .. ")")
        out:t("|H(jω)| = √[(" .. joinsum(re) .. ")² + (" .. joinsum(im) .. ")²]")
        out:t("∠H(jω) = atan2(" .. joinsum(im) .. ", " .. joinsum(re) .. ")")
        if #Hterms == 2 and near(Hterms[1].c, Hterms[2].c) then
          local d1, d2 = Hterms[1].d, Hterms[2].d
          local mid = (d1 + d2) / 2
          out:t("Symmetric trick: factor e^(-j" .. expoArg(mid, "ω") .. "): H = " .. cmul(Hterms[1].c * 2, "e^(-j" .. expoArg(mid, "ω") .. ")·cos(" .. expoArg(abs(d2 - d1) / 2, "ω") .. ")"))
          out:t("  ⇒ |H| = " .. cmul(cabs(Hterms[1].c) * 2, "|cos(" .. expoArg(abs(d2 - d1) / 2, "ω") .. ")|") .. ",  ∠H = -" .. expoArg(mid, "ω") .. " (+π where cos<0)")
        end
      else
        out:t("H has several delayed parts: |H(jω)| = |Σ terms|; each e^(-jωt0) adds phase -ω·t0")
        out:t("Tip: factor out e^(-jω·t_mid) to make the rest real (e.g. (1-e^(-j2ω))/(jω) = e^(-jω)·2sin(ω)/ω)")
      end
    end
  else
    local ok, Nn, Dd, mp = pcall(combineDT, Hterms)
    if ok then
      local nr, ni = reImPoly(Nn, true)
      local dr, di = reImPoly(Dd, true)
      out:t("Use e^(-jkΩ) = cos(kΩ) - j sin(kΩ):")
      out:t("  numerator = (" .. nr .. ") + j(" .. (ni == "0" and "0" or ni) .. ")")
      out:t("  denominator = (" .. dr .. ") + j(" .. (di == "0" and "0" or di) .. ")")
      out:t("|H| = √(Re²+Im²) of numerator / √(Re²+Im²) of denominator")
      local function acorr(p)
        p = ptrim(p)
        local r = {}
        for k = 0, p.n do
          local s = ZERO
          for i = 0, p.n - k do s = s + p[i] * cconj(p[i + k]) end
          r[k] = s.re
        end
        local terms = {fmtR(r[0])}
        for k = 1, p.n do if abs(r[k]) > 1e-12 then terms[#terms + 1] = cmul(cx(2 * r[k]), "cos(" .. ((k == 1) and "Ω" or (k .. "Ω")) .. ")") end end
        return joinsum(terms), r, p.n
      end
      local ns, rn, dn1 = acorr(Nn)
      local ds, rd, dn2 = acorr(Dd)
      out:t("Expanding the squares (cos² + sin² = 1):")
      out:t("  |H|² = (" .. ns .. ") / (" .. ds .. ")")
      local prop = (dn1 == dn2)
      local ratio = (abs(rd[0]) > 1e-12) and rn[0] / rd[0] or nil
      if prop and ratio then
        for k = 0, dn1 do if abs(rn[k] - ratio * rd[k]) > 1e-9 then prop = false end end
      else prop = false end
      if prop then out:r("Numerator and denominator are proportional → |H| = " .. fmtR(math.sqrt(ratio)) .. " for every Ω  (ALL-PASS)") end
      out:t("∠H = ∠numerator - ∠denominator" .. ((mp ~= 0) and (" + " .. (-mp) .. "Ω") or ""))
    end
  end
  local ws = dt and {0, pi / 4, pi / 2, 3 * pi / 4, pi, 3 * pi / 2} or {0, 0.5, 1, 2, 5, 10, 100}
  for _, w in ipairs(ws) do
    local okv, v = pcall(f, w)
    if okv and v and v.re == v.re then
      if cabs(v) < 1e-9 then out:t((dt and "  Ω = " or "  ω = ") .. fmtR(w) .. ":  |H| = 0  (phase undefined)")
      else out:t((dt and "  Ω = " or "  ω = ") .. fmtR(w) .. ":  |H| = " .. fmtR(cabs(v)) .. ",  ∠H = " .. fmtR(carg(v)) .. " rad") end
    else
      out:t((dt and "  Ω = " or "  ω = ") .. fmtR(w) .. ":  undefined (pole / limit)")
    end
  end
  if not dt and #combineFT(Hterms) == 1 then out:t("  As ω→∞: |H| → " .. fmtR(cln(cabs(f(1e7)) * 1e4) / 1e4) .. " (approx)") end
end
-- filter type and linear phase
function filterInfo(out, Hterms, hSig, dt)
  local f = function(w) if dt then return dtEval(Hterms, w) end return ftEval(Hterms, cx(0, w)) end
  local function mag(w) local ok, v = pcall(f, w); if ok and v and v.re == v.re then return cabs(v) end; return nil end
  local pts = dt and {0, pi / 4, pi / 2, 3 * pi / 4, pi} or {0, 0.5, 1, 2, 5, 20, 200}
  local m = {}
  for i, w in ipairs(pts) do m[i] = mag(w) or 0 end
  local mx = 0
  for _, v in ipairs(m) do mx = math.max(mx, v) end
  if mx < 1e-12 then return end
  local lo, hi = m[1] / mx, m[#m] / mx
  local mid = 0
  for i = 2, #m - 1 do mid = math.max(mid, m[i] / mx) end
  local kind
  local minv = 1
  for _, v in ipairs(m) do minv = math.min(minv, v / mx) end
  if minv > 0.98 then kind = "all-pass (flat magnitude)"
  elseif lo > 0.7 and hi < 0.3 then kind = "low-pass (passes low frequencies, blocks high)"
  elseif lo < 0.3 and hi > 0.7 then kind = "high-pass (blocks low frequencies, passes high)"
  elseif lo < 0.3 and hi < 0.3 and mid > 0.7 then kind = "band-pass (passes a middle band)"
  elseif lo > 0.7 and hi > 0.7 and minv < 0.3 then kind = "band-stop / notch"
  else kind = "mixed shape (see the magnitude plot)" end
  out:h("Filter type")
  out:t("|H| relative to its max at " .. (dt and "Ω = 0 … π" or "ω = 0 … large") .. ": " .. (function() local t = {}; for i = 1, #m do t[#t + 1] = decstr(cln(m[i] / mx)) end; return table.concat(t, ", ") end)())
  out:r("Looks like a " .. kind)
  -- linear phase: finite DT h symmetric about a center
  if dt and hSig then
    local lo2, hi2 = hSig:dtSupport()
    if lo2 then
      local c = (lo2 + hi2) / 2
      local sym, anti = true, true
      for n = lo2, hi2 do
        local a, b = hSig:eval(n), hSig:eval(lo2 + hi2 - n)
        if not near(a, b) then sym = false end
        if not near(a, -b) then anti = false end
      end
      if sym or anti then
        out:h("Linear phase")
        out:t("h[n] is " .. (sym and "symmetric" or "antisymmetric") .. " about n = " .. fmtR(c))
        out:t("So H(e^(jΩ)) = e^(-jΩ·" .. fmtR(c) .. ")·(" .. (sym and "real" or "imaginary") .. " function)")
        out:r("α = " .. fmtR(c) .. ":  e^(jαΩ)H(e^(jΩ)) is " .. (sym and "real" or "purely imaginary"))
        local terms = {}
        for n = lo2, hi2 do
          local k = n - c
          if k > 1e-9 then
            local v = hSig:eval(n)
            if cabs(v) > 1e-12 then terms[#terms + 1] = cmul(v * (sym and 2 or cx(0, -2)), (sym and "cos(" or "sin(") .. expoArg(k, "Ω") .. ")") end
          elseif abs(k) < 1e-9 then terms[#terms + 1] = fmtC(hSig:eval(n)) end
        end
        out:t("e^(jαΩ)H(e^(jΩ)) = " .. joinsum(terms))
      end
    end
  end
end

-- parse "lhs = rhs" difference/differential equation -> A (y side), B (x side), shift
function parseDE(lhs, rhs, dt, env)
  local fn = {y = true, x = true}
  local L = deSide(parse(lhs, {fnames = fn}), dt, env)
  local R = deSide(parse(rhs, {fnames = fn}), dt, env)
  local A = padd(L.Y, pscale(R.Y, -1))
  local B = padd(R.X, pscale(L.X, -1))
  local shift = 0
  if dt then
    -- remove the common offset: lowest power present in A or B
    local mn = 1e9
    for _, p in ipairs({A, B}) do for i = 0, p.n do if cabs(p[i]) > 1e-12 then mn = math.min(mn, i); break end end end
    local function down(p)
      local r = {n = math.max(0, p.n - mn)}
      for i = 0, r.n do r[i] = p[i + mn] or ZERO end
      return ptrim(r)
    end
    A, B = down(A), down(B)
    shift = mn - 20
  end
  return A, B, shift
end
addTool({
  name = "Frequency response H",
  help = "Diff. eq. like y''+3y'+2y=x'+x  /  y[n]-0.5y[n-1]=x[n]  or system y(t)=x(t)+x(t-1). Optional input x.",
  fields = {{"equation", "y'+2y=x'+x"}, {"input x (optional)", "e^(-t)u(t)"}},
  run = function(v, ctx, out)
    local src = v[1]
    local lhs, rhs = splitEq(src)
    if not lhs then error("need an equation with =", 0) end
    local lt = preprocess(lhs):gsub("%s", "")
    local dt = (src:find("%[") ~= nil)
    local var = V(dt)
    local mode = dt and "D" or "F"
    local Hstr, hSig, Hterms
    if lt == "y(t)" or lt == "y[n]" then
      -- explicit system: find h by input δ
      out:h("Impulse response (input δ)")
      local defs = {}
      for k2, d in pairs(ctx.defs) do defs[k2] = d end
      defs.x = {param = var, body = parse(dt and "delta[n]" or "delta(t)"), dt = dt}
      local node = P(ctx, rhs, {x = true})
      local cv = mkConv(var, dt, ctx.env, defs)
      hSig = cv:sig(node)
      out:r("h" .. (dt and "[n]" or "(t)") .. " = " .. hSig:compact(var))
      out:h("Frequency response")
      out:t(dt and "x[n] = e^(jΩn) => y[n] = H(e^(jΩ))e^(jΩn),  H = Σ h[n]e^(-jΩn)" or "x(t) = e^(jωt) => y(t) = H(jω)e^(jωt),  H = ∫ h(t)e^(-jωt)dt")
      local T, I
      if dt then T, I = dtTransform(hSig, "D") else T, I = ctTransform(hSig, "F") end
      Hterms = T
      Hstr = ftSumStr(T, I, mode, dt)
      out:r((dt and "H(e^(jΩ)) = " or "H(jω) = ") .. Hstr)
      if not dt and #T > 1 and #combineFT(T) == 1 then
        local parts = {}
        for _, g in ipairs(combineFT(T)) do
          local ds = delayStr(g.d, "F")
          parts[#parts + 1] = (ds ~= "" and (ds .. "·[") or "") .. ratStr(g.N, g.D, "F") .. (ds ~= "" and "]" or "")
        end
        out:r("       = " .. joinsum(parts))
      end
    else
      local A, B, sh = parseDE(lhs, rhs, dt, ctx.env)
      out:h("Transform both sides")
      if dt and sh < 0 then out:t("The equation has advances (x[n+k] or y[n+k]); multiply through by e^(-jΩ·" .. (-sh) .. ") to write everything with delays") end
      if dt then
        out:t("Use x[n-k] <-> e^(-jΩk)X  (delay property)")
        out:t("(" .. pstrQ(A, "D") .. ")Y = (" .. pstrQ(B, "D") .. ")X")
        Hstr = "(" .. pstrQ(B, "D") .. ")/(" .. pstrQ(A, "D") .. ")"
        out:r("H(e^(jΩ)) = Y/X = " .. ratStr(B, A, "D"))
      else
        out:t("Use d^k/dt^k <-> (jω)^k  (differentiation property)")
        out:t("(" .. pstr(A, "jω", true) .. ")Y(jω) = (" .. pstr(B, "jω", true) .. ")X(jω)")
        Hstr = "(" .. pstr(B, "jω", true) .. ")/(" .. pstr(A, "jω", true) .. ")"
        out:r("H(jω) = Y(jω)/X(jω) = " .. ratStr(B, A, "F"))
      end
      out:h("Impulse response h = inverse of H")
      hSig = inverseXform(Hstr, mode, ctx.env, nil, out)
      out:r("h" .. (dt and "[n]" or "(t)") .. " = " .. hSig:compact(var))
      if dt then
        out:h("Check h[n] by running the difference equation")
        local a0 = A[0]
        if cabs(a0) < 1e-12 then
          out:t("(skipped: the y[n] term has no undelayed coefficient after rewriting)")
        else
        local rhsS = {}
        for k = 0, B.n do if cabs(B[k]) > 1e-12 then rhsS[#rhsS + 1] = cmul(B[k], "x[" .. shiftStr("n", k) .. "]") end end
        for k = 1, A.n do if cabs(A[k]) > 1e-12 then rhsS[#rhsS + 1] = cmul(-A[k], "y[" .. shiftStr("n", k) .. "]") end end
        out:t("y[n] = (1/" .. fmtC(a0) .. ")·[" .. joinsum(rhsS) .. "],  x = δ[n], y = 0 for n < 0")
        local yv = {}
        local okAll = true
        for n = 0, 7 do
          local s = ZERO
          for k = 0, B.n do if n - k == 0 then s = s + B[k] end end
          for k = 1, A.n do if n - k >= 0 then s = s - A[k] * yv[n - k] end end
          yv[n] = s / a0
          local fv = hSig:eval(n)
          if not near(fv, yv[n], 1e-7) then okAll = false end
          out:t("  h[" .. n .. "] = " .. fmtC(ccln(yv[n])) .. "   (formula gives " .. fmtC(ccln(fv)) .. ")")
        end
        out:t(okAll and "Recursion matches the formula (OK)" or "Recursion and formula DISAGREE (please report)")
        end
      end
      if dt then Hterms = dtTransform(hSig, "D") else Hterms = ctTransform(hSig, "F") end
    end
    pcall(ltiProps, hSig, out)
    pcall(magPhase, out, Hterms, dt)
    pcall(filterInfo, out, Hterms, hSig, dt)
    out:plot({kind = "freq", f = function(w) if dt then return dtEval(Hterms, w) end return ftEval(Hterms, cx(0, w)) end, label = "|H|", mode = mode, phase = true})
    out:plot({kind = "sig", sig = hSig, label = "h"})
    if v[2] and v[2] ~= "" then
      out:h("Output for input x")
      local X = toSig(ctx, P(ctx, v[2]), dt)
      local eig = (#X.bp == 0 and #X.imps == 0)
      if eig then for _, m in ipairs(X.seg[1]) do if m.k > 0 or (dt and abs(cabs(m.s) - 1) > 1e-9) or (not dt and abs(m.s.re) > 1e-12) then eig = false end end end
      if eig then
        out:t("x is a sum of complex exponentials (sinusoids): each e^(j" .. (dt and "Ωn" or "ωt") .. ") passes through multiplied by H at that frequency")
        local yS = {}
        local Hf = function(w) if dt then return dtEval(Hterms, w) end return ftEval(Hterms, cx(0, w)) end
        for _, m in ipairs(X.seg[1]) do
          local w = dt and carg(m.s) or m.s.im
          local hv = Hf(w)
          out:t("  " .. (dt and "Ω = " or "ω = ") .. fmtR(w) .. ":  H = " .. fmtC(hv) .. "  (|H| = " .. fmtR(cabs(hv)) .. ", ∠H = " .. fmtR(carg(hv)) .. ")")
          yS[#yS + 1] = M(m.c * hv, 0, m.s)
        end
        out:t("For a real sinusoid: A cos(Ω0" .. (dt and "n" or "t") .. " + φ) → A|H|cos(Ω0" .. (dt and "n" or "t") .. " + φ + ∠H)")
        local Y = newSig(dt); Y.seg = {mergeS(yS, dt)}; Y:normalize()
        out:r("y" .. (dt and "[n]" or "(t)") .. " = " .. Y:compact(var))
        out:plot({kind = "sig", sig = Y, label = "y"})
        return
      end
      local T, I
      if dt then T, I = dtTransform(X, "D") else T, I = ctTransform(X, "F") end
      local Xs = ftSumStr(T, I, mode, dt)
      out:t((dt and "X(e^(jΩ)) = " or "X(jω) = ") .. Xs)
      out:t("Y = X·H  (convolution property)")
      local ok, Y = pcall(function()
        local o2 = newOut()
        local sig = inverseXform("(" .. Xs .. ")*(" .. Hstr .. ")", mode, ctx.env, nil, o2)
        for _, l in ipairs(o2.lines) do out.lines[#out.lines + 1] = l end
        return sig
      end)
      if not ok then
        out:t("(using convolution instead: " .. tostring(Y) .. ")")
        Y = sconv(X, hSig)
      end
      out:r("y" .. (dt and "[n]" or "(t)") .. " = " .. Y:compact(var))
      out:plot({kind = "sig", sig = Y, label = "y"})
    end
  end,
})

-- ===== Fourier series =====
-- e^{-jk·theta} written as a function of k
local function kExp(theta)
  theta = cln(theta)
  if abs(theta) < 1e-12 then return "" end
  local p, q = ratapprox(theta / pi, 64, 1e-9)
  if p and q == 1 then
    if p % 2 == 0 then return "" end
    return "(-1)^k"
  end
  if p and q == 2 then
    -- e^{-jθ} = ±j
    local b = cexp(cx(0, -theta))
    return (b.im > 0) and "j^k" or "(-j)^k"
  end
  if theta < 0 then return "e^(jk" .. expoArg(-theta, "") .. ")" end
  return "e^(-jk" .. expoArg(theta, "") .. ")"
end
-- string for λ = s - jkω0 (denominator factor), plus sign normalization
local function lamStr(s, w0)
  s = tocx(s)
  local wk = (abs(w0 - 1) < 1e-12) and "k" or ("k" .. expoArg(w0, ""))
  if isz(s, 1e-12) then return "jk" .. expoArg(w0, ""):gsub("^1$", ""), -1 end
  if abs(s.re) < 1e-12 then
    -- j(Im s - kω0): the j is moved into the coefficient
    return "(" .. fmtR(s.im) .. " - " .. wk .. ")", 2
  end
  -- (s - jkω0): make real part positive by factoring -1
  local sign = 1
  local re, im = s.re, s.im
  if re < 0 then sign = -1; re, im = -re, -im end
  local body = fmtR(re)
  if abs(im) > 1e-12 then body = body .. (im > 0 and " + " or " - ") .. fmtImag(abs(im)):gsub("^%-", "") end
  body = body .. ((sign == 1) and " - j" or " + j") .. wk
  return "(" .. body .. ")", sign
end
local function sinhRecognize(x)
  for a = 1, 4 do
    for q = 1, 8 do
      local sh = (math.exp(a) - math.exp(-a)) / q
      local ch = (math.exp(a) + math.exp(-a)) / q
      local es = (a == 1) and "e" or ("e^" .. a)
      if abs(abs(x) - sh) < 1e-9 * abs(x) then return (x < 0 and "-" or "") .. "(" .. es .. " - e^(-" .. a .. "))" .. ((q > 1) and ("/" .. q) or "") end
      if abs(abs(x) - ch) < 1e-9 * abs(x) then return (x < 0 and "-" or "") .. "(" .. es .. " + e^(-" .. a .. "))" .. ((q > 1) and ("/" .. q) or "") end
    end
  end
  return nil
end
local function coefStr(c)
  c = ccln(c)
  if isreal(c) then
    local s = sinhRecognize(c.re)
    if s then return s end
  end
  return fmtC(c)
end

-- general a_k for one period (CT). Returns list of lines and set of singular k
local function fsGeneralCT(Xp, T, w0, out)
  local groups = {}
  local singular = {}
  local function add(coef, theta, den, pw)
    theta = cln(theta)
    -- reduce theta mod 2π into (-π, π]
    local r = theta - 2 * pi * round(theta / (2 * pi))
    if abs(r + pi) < 1e-9 then r = pi end
    theta = cln(r)
    local key = string.format("%.9f", theta) .. "|" .. den
    for _, g in ipairs(groups) do if g.key == key then g.c = g.c + coef; return end end
    groups[#groups + 1] = {key = key, c = coef, theta = theta, den = den, pw = pw}
  end
  for _, pc in ipairs(Xp:monoWindows()) do
    local m = pc.S[1]
    local a, b = pc.lo, pc.hi
    local s, c, mk = m.s, m.c, m.k
    local inte = segStr({M(c, mk, s)}, "t", false)
    local lam, sg = lamStr(s, w0)
    out:t("∫[" .. fmtR(a) .. "→" .. fmtR(b) .. "] " .. inte .. "·e^(-jkω0t) dt  = " .. ((isz(c - ONE)) and "" or (coefStr(c) .. "·")) .. "∫ " .. (mk > 0 and (powStr("t", mk) .. "·") or "") .. "e^(λt) dt,  λ = " .. (isz(s) and "-jkω0" or (fmtC(s) .. " - jkω0")))
    if mk == 0 then out:t("   antiderivative e^(λt)/λ, evaluate at " .. fmtR(b) .. " and " .. fmtR(a))
    else out:t("   by parts: e^(λt)·Σ(-1)^i m!/(m-i)!·t^(m-i)/λ^(i+1),  m = " .. mk) end
    if abs(s.im) > 1e-12 and isz(cx(s.re, 0)) then
      local ks = s.im / w0
      if isint(ks) then singular[round(ks)] = true end
    end
    local fk = fact(mk)
    for _, lim in ipairs({{b, 1}, {a, -1}}) do
      local x, sgn = lim[1], lim[2]
      for i = 0, mk do
        -- c e^{s x} x^{m-i} (-1)^i m!/(m-i)! / λ^{i+1}
        local coef = c * cexp(s * x) * cx(x ^ (mk - i)) * (((i % 2 == 1) and -1 or 1) * fk / fact(mk - i)) * sgn
        local den
        if isz(s, 1e-12) then
          -- λ = -jkω0  → 1/λ^{i+1} = 1/(-jω0)^{i+1} · 1/k^{i+1}
          coef = coef / cpow(cx(0, -w0), i + 1)
          den = (i == 0) and "k" or ("k^" .. (i + 1))
        else
          if sg == -1 then coef = coef * cx(((i + 1) % 2 == 1) and -1 or 1) end
          if sg == 2 then coef = coef / cpow(J, i + 1) end
          den = lam .. ((i > 0) and ("^" .. (i + 1)) or "")
        end
        if cabs(coef) > 1e-13 then add(coef / T, w0 * x, den, i) end
      end
    end
  end
  -- group numerators over a common denominator
  local dens = {}
  -- combine e^{jkθ} and e^{-jkθ} pairs into cos / sin
  local items = {}
  local usedG = {}
  for i, g in ipairs(groups) do
    if not usedG[i] and cabs(g.c) > 1e-12 then
      usedG[i] = true
      local done = false
      if abs(g.theta) > 1e-9 and abs(abs(g.theta) - pi) > 1e-9 then
        for j = i + 1, #groups do
          local h = groups[j]
          if not usedG[j] and h.den == g.den and abs(h.theta + g.theta) < 1e-9 then
            local a, b = g.c, h.c
            if g.theta < 0 then a, b = h.c, g.c end
            local th = abs(g.theta)
            local A, B = a + b, (b - a) * J
            usedG[j] = true
            if cabs(A) > 1e-12 then items[#items + 1] = {c = A, E = "cos(" .. expoArg(th, "k") .. ")", den = g.den} end
            if cabs(B) > 1e-12 then items[#items + 1] = {c = B, E = "sin(" .. expoArg(th, "k") .. ")", den = g.den} end
            done = true
            break
          end
        end
      end
      if not done then items[#items + 1] = {c = g.c, E = kExp(-g.theta * -1), den = g.den} end
    end
  end
  for _, g in ipairs(items) do
    if cabs(g.c) > 1e-12 then
      local num = coefStr(g.c)
      local E = g.E
      local top
      if E == "" then top = num
      elseif num == "1" then top = E
      elseif num == "-1" then top = "-" .. E
      else top = ((topSum(num) or num:find("/")) and ("(" .. num .. ")") or num) .. "·" .. E end
      local d
      for _, x in ipairs(dens) do if x.den == g.den then d = x end end
      if not d then d = {den = g.den, tops = {}}; dens[#dens + 1] = d end
      d.tops[#d.tops + 1] = top
    end
  end
  local parts = {}
  for _, d in ipairs(dens) do
    local num = joinsum(d.tops)
    if #d.tops > 1 then num = "[" .. num .. "]" end
    local den = d.den
    if den:find("[%^ ]") and not den:find("^%(") then den = "(" .. den .. ")" end
    parts[#parts + 1] = num .. "/" .. den
  end
  if #parts == 0 then return "0", singular end
  return joinsum(parts), singular
end

local function fsTable(out, list, isDT, N)
  out:h("Coefficient table (magnitude and phase)")
  for _, e in ipairs(list) do
    local v = e.v
    local mag, ph = cabs(v), carg(v)
    out:r("a_" .. e.k .. " = " .. fmtC(v) .. ((not isreal(v) and not isreal(v * J)) and ("  = " .. fmtPolar(v)) or ""))
    out:t("     |a_" .. e.k .. "| = " .. fmtR(mag) .. ((mag > 1e-12) and (",  ∠ = " .. fmtR(ph) .. " rad") or ",  ∠ undefined (a_k = 0)"))
  end
end

addTool({
  name = "Fourier series (CT/DT)",
  help = "Give one period of x (or a periodic expression). Period T or N (blank = find it). Gives the general a_k, a table with |a_k| and phase, Parseval, and the K-term approximation.",
  fields = {{"x over one period (or periodic) =", "(abs(t)<1)"}, {"period T or N (blank = auto)", "4"}, {"show k from -K to K, K =", "3"}},
  run = function(v, ctx, out)
    local node = P(ctx, v[1])
    local dt = isDTexpr(node, ctx)
    local var = V(dt)
    local X = toSig(ctx, node, dt)
    local K = round(realof(evalN(P(ctx, (v[3] ~= "" and v[3] or "3")), ctx.env)))
    local periodicInput = (#X.bp == 0 and #X.imps == 0)
    local T
    if v[2] == nil or v[2]:gsub("%s", "") == "" then
      if not periodicInput then error("enter the period T (or N) for a one-period signal", 0) end
      local o2 = newOut()
      T = periodInfo(X, o2)
      if not T then error("signal is not periodic", 0) end
      out:h("Period")
      for _, l in ipairs(o2.lines) do out.lines[#out.lines + 1] = l end
    else
      T = realof(evalN(P(ctx, v[2]), ctx.env), "period")
    end
    local w0 = 2 * pi / T
    out:h("Setup")
    out:t((dt and "N = " or "T = ") .. fmtR(T) .. ",  " .. (dt and "Ω0 = 2π/N = " or "ω0 = 2π/T = ") .. fmtR(w0))
    out:t(dt and "x[n] = Σ[k=<N>] a_k e^(jkΩ0n),   a_k = (1/N) Σ[n=<N>] x[n] e^(-jkΩ0n)" or "x(t) = Σ a_k e^(jkω0t),   a_k = (1/T) ∫[T] x(t) e^(-jkω0t) dt")
    local acoef = {}
    if periodicInput then
      out:h("Read the coefficients off (Euler)")
      out:t("x = " .. X:compact(var))
      out:t("Write every cos/sin with Euler: cos θ = (e^(jθ)+e^(-jθ))/2, sin θ = (e^(jθ)-e^(-jθ))/(2j)")
      local coef = {}
      local Nn = dt and round(T) or nil
      for _, m in ipairs(X.seg[1]) do
        local w = dt and carg(m.s) or m.s.im
        local kk = w / w0
        if m.k > 0 or (not dt and abs(m.s.re) > 1e-12) or (dt and abs(cabs(m.s) - 1) > 1e-9) or not isint(kk) then
          error("not periodic with this period", 0)
        end
        kk = round(kk)
        if dt then kk = kk % Nn; if kk > Nn / 2 then kk = kk - Nn end end
        coef[kk] = (coef[kk] or ZERO) + m.c
        out:t("  " .. cmul(m.c, (abs(w) < 1e-12) and "1" or ("e^(" .. ((w < 0) and "-" or "") .. "j" .. expoArg(abs(w), var) .. ")")) .. " : frequency " .. fmtR(w) .. " = " .. kk .. "·" .. (dt and "Ω0" or "ω0") .. "  →  a_" .. kk .. " gets " .. fmtC(m.c))
      end
      local keys = {}
      for kk in pairs(coef) do keys[#keys + 1] = kk end
      table.sort(keys)
      for _, kk in ipairs(keys) do acoef[#acoef + 1] = {k = kk, v = ccln(coef[kk])} end
      out:t("All other a_k = 0" .. (dt and (" (and a_k repeats every N = " .. Nn .. ")") or ""))
      fsTable(out, acoef, dt, T)
      local pw = 0
      for _, e in ipairs(acoef) do pw = pw + cabs(e.v) ^ 2 end
      out:t("Parseval: average power P = Σ|a_k|² = " .. fmtR(pw))
    else
      local lo, hi
      local sLo, sHi = X.bp[1] or -INF, X.bp[#X.bp] or INF
      local finite = #X.seg[1] == 0 and #X.seg[#X.seg] == 0
      if dt then
        if finite and sLo < 0 then lo = round(sLo) else lo = 0 end
        hi = lo + round(T) - 1
      else
        if finite and sLo >= -T / 2 - 1e-9 and sHi <= T / 2 + 1e-9 and sLo < 0 then lo, hi = -T / 2, T / 2
        elseif finite and sLo >= 0 and sHi <= T + 1e-9 then lo, hi = 0, T
        elseif finite and sHi - sLo <= T + 1e-9 then lo, hi = sLo, sLo + T
        else lo, hi = 0, T end
      end
      local Xp = smul(X, dt and swindow(lo, hi + 1, true) or swindow(lo, hi, false))
      out:h("One period")
      out:t("Use the period " .. fmtR(lo) .. (dt and " ≤ n ≤ " or " < t < ") .. fmtR(hi) .. ":  x = " .. Xp:compact(var))
      if dt then
        local Nn = round(T)
        local vals, raw = {}, {}
        for n = lo, hi do vals[#vals + 1] = "x[" .. n .. "]=" .. fmtC(Xp:eval(n)) end
        out:t("values: " .. table.concat(vals, ", "))
        out:h("General a_k")
        local terms = {}
        local used = {}
        for n = lo, hi do
          local xv = Xp:eval(n)
          if not used[n] and cabs(xv) > 1e-12 then
            used[n] = true
            local m2 = -n
            local xm = (m2 >= lo and m2 <= hi and m2 ~= n) and Xp:eval(m2) or nil
            local arg = expoArg(w0 * abs(n), "k")
            if n == 0 then terms[#terms + 1] = fmtC(xv)
            elseif xm and near(xm, xv) then used[m2] = true; terms[#terms + 1] = cmul(xv * 2, "cos(" .. arg .. ")")
            elseif xm and near(xm, -xv) then used[m2] = true; terms[#terms + 1] = cmul(xv * (n > 0 and cx(0, -2) or cx(0, 2)), "sin(" .. arg .. ")")
            else terms[#terms + 1] = cmul(xv, "e^(" .. ((n > 0) and "-" or "") .. "j" .. arg .. ")") end
          end
        end
        out:t("a_k = (1/" .. Nn .. ")·[ " .. joinsum(terms) .. " ]")
        out:t("  (pairs x[n], x[-n] combine: e^(-jkΩ0n) + e^(jkΩ0n) = 2cos(kΩ0n))")
        -- block of ones → geometric closed form
        local ones, first, last = true, nil, nil
        for n = lo, hi do
          local xv = Xp:eval(n)
          if cabs(xv) > 1e-12 then
            if not near(xv, ONE) then ones = false end
            first = first or n; last = n
          elseif first and not last then ones = false end
        end
        if ones and first and last > first then
          local L = last - first + 1
          out:t("x is 1 for " .. first .. " ≤ n ≤ " .. last .. " (" .. L .. " ones): geometric sum, for k ≠ 0 (mod N):")
          out:t("  a_k = (1/" .. Nn .. ")·" .. ((first ~= 0) and ("e^(-jk" .. expoArg(w0 * first, "") .. ")·") or "") .. "(1 - e^(-jk" .. expoArg(w0 * L, "") .. "))/(1 - e^(-jk" .. expoArg(w0, "") .. "))")
          out:t("  a_0 = " .. L .. "/" .. Nn .. " = " .. fmtR(L / Nn))
        end
        for kk = 0, Nn - 1 do
          local val = ZERO
          for n = lo, hi do val = val + Xp:eval(n) * cexp(cx(0, -kk * w0 * n)) end
          acoef[#acoef + 1] = {k = kk, v = ccln(val / T)}
        end
        fsTable(out, acoef, true, T)
        out:t("(a_k is periodic with period N = " .. Nn .. ";  a_-k = a_(N-k))")
      else
        out:h("General a_k (k ≠ 0)")
        out:t("a_k = (1/" .. fmtR(T) .. ")·Σ over the pieces of ∫ x(t)e^(-jkω0t) dt,   ω0 = " .. fmtR(w0))
        local gen, singular = fsGeneralCT(Xp, T, w0, out)
        out:t("Simplify with e^(-jkπ) = (-1)^k, e^(-jk2π) = 1:")
        out:r("a_k = " .. gen)
        local a0 = Xp:integrate(lo, hi) / T
        out:h("a_0 (average value)")
        out:t("a_0 = (1/T)∫[T] x(t) dt = " .. coefStr(Xp:integrate(lo, hi)) .. "/" .. fmtR(T))
        out:r("a_0 = " .. coefStr(ccln(a0)))
        local sk = {}
        for kk in pairs(singular) do if kk ~= 0 then sk[#sk + 1] = kk end end
        table.sort(sk)
        for _, kk in ipairs(sk) do
          local e = sexp(cx(0, -kk * w0), false)
          local val = smul(Xp, e):integrate(lo, hi) / T
          out:t("k = " .. kk .. " makes a denominator 0 → compute separately: a_" .. kk .. " = " .. fmtC(ccln(val)))
        end
        for kk = -K, K do
          local e = sexp(cx(0, -kk * w0), false)
          acoef[#acoef + 1] = {k = kk, v = ccln(smul(Xp, e):integrate(lo, hi) / T)}
        end
        fsTable(out, acoef, false, T)
        local okP, Pv = pcall(function() return smul(Xp, conjSig(Xp)):integrate(lo, hi) / T end)
        if okP then out:t("Parseval: P = (1/T)∫|x|² dt = " .. fmtC(Pv) .. " = Σ over all k of |a_k|²") end
      end
    end
    -- K-term approximation
    if not dt then
      local S = {}
      for _, e in ipairs(acoef) do
        if abs(e.k) <= K and cabs(e.v) > 1e-12 then
          S[#S + 1] = M(e.v, 0, dt and cexp(cx(0, e.k * w0)) or cx(0, e.k * w0))
        end
      end
      local A = newSig(dt); A.seg = {mergeS(S, dt)}; A:normalize()
      out:h("Approximation with |k| ≤ " .. K)
      out:t("x_" .. K .. (dt and "[n]" or "(t)") .. " = Σ[k=-" .. K .. "→" .. K .. "] a_k e^(jk" .. (dt and "Ω0n" or "ω0t") .. ")  (pair k and -k with Euler)")
      out:r("x_" .. K .. " = " .. A:compact(var))
      out:plot({kind = "sig", sig = A, label = "x_" .. K .. " (partial sum)"})
    end
    out:plot({kind = "fn", dt = true, label = "|a_k|", f = function(k) for _, e in ipairs(acoef) do if e.k == k then return cx(cabs(e.v)) end end; return ZERO end})
    out:plot({kind = "fn", dt = true, label = "phase of a_k", f = function(k) for _, e in ipairs(acoef) do if e.k == k then return cx(cabs(e.v) > 1e-12 and carg(e.v) or 0) end end; return ZERO end})
  end,
})


-- ===== Complex numbers =====
addTool({
  name = "Complex numbers",
  help = "Cartesian/polar with Euler steps. e.g. (3+j)/(1-j), 2e^(j3pi/4)",
  fields = {{"z =", "(-2+j)/(1+j)"}},
  run = function(v, ctx, out)
    local node = P(ctx, v[1])
    out:h("Steps")
    -- Euler expansions
    contains(node, function(n)
      if n.k == "call" and n.name == "exp" then
        local ok, a = pcall(evalN, n.args[1], ctx.env)
        if ok and abs(a.im) > 1e-12 then
          local th = a.im
          local pre = abs(a.re) > 1e-12 and ("e^(" .. fmtR(a.re) .. ")·") or ""
          out:t(tostr(n) .. " = " .. pre .. "(cos(" .. fmtR(th) .. ") + j sin(" .. fmtR(th) .. ")) = " .. fmtC(cexp(a)))
        end
      end
      return false
    end)
    if node.k == "div" then
      local a, b = evalN(node.a, ctx.env), evalN(node.b, ctx.env)
      out:t("Numerator = " .. fmtC(a) .. ",  denominator = " .. fmtC(b))
      out:t("Multiply top & bottom by conj(den) = " .. fmtC(cconj(b)) .. ":")
      out:t("  = (" .. fmtC(a * cconj(b)) .. ")/" .. fmtR(cabs(b) ^ 2))
      out:t("Polar: |num|/|den| = " .. fmtR(cabs(a)) .. "/" .. fmtR(cabs(b)) .. ",  ∠num - ∠den = " .. fmtR(carg(a)) .. " - (" .. fmtR(carg(b)) .. ")")
    end
    local z = evalN(node, ctx.env)
    out:h("Result")
    out:r("Cartesian: " .. fmtC(z))
    local m, ang = cabs(z), carg(z)
    local function sq(x) local s = fmtR(x); if x < 0 or s:find("[/ ]") then s = "(" .. s .. ")" end; return s .. "²" end
    out:t("|z| = √(" .. sq(z.re) .. " + " .. sq(z.im) .. ") = " .. fmtR(m))
    local q = ""
    if z.re < 0 then q = "  (Re<0: arctan(" .. fmtR(z.im / z.re) .. ") " .. (z.im >= 0 and "+ π" or "- π") .. ")"
    elseif abs(z.re) > 1e-12 then q = "  (= arctan(" .. fmtR(z.im / z.re) .. "))" end
    out:t("∠z = " .. fmtR(ang) .. " rad = " .. fmtR(ang * 180 / pi) .. "°" .. q)
    out:r("Polar: " .. fmtPolar(z))
    out:t("Re = " .. fmtR(z.re) .. ",  Im = " .. fmtR(z.im) .. ",  conj = " .. fmtC(cconj(z)))
  end,
})

-- ===== Graph =====
addTool({
  name = "Graph signals",
  help = "Plot up to 3 signals (CT in t, DT in n). Impulses drawn as arrows. Also X(s)=... or X(z)=... to plot the causal inverse.",
  fields = {{"f1 =", "u(t+1)-u(t-1)"}, {"f2 =", ""}, {"f3 =", ""}},
  run = function(v, ctx, out)
    out:h("Plots")
    for i = 1, 3 do
      local tx = v[i] and preprocess(v[i]):gsub("%s", "") or ""
      local tf, body = tx:match("^%a%((%a)%)=(.+)$")
      if tf == "s" or tf == "z" then
        -- plot the causal inverse transform
        local mode = (tf == "s") and "L" or "Z"
        local q = setmetatable({lines = {}, plots = {}}, Out)
        local ok, sig = pcall(inverseXform, body, mode, ctx.env, nil, q)
        if ok then
          out:t("f" .. i .. ": causal inverse of " .. v[i])
          out:r("  = " .. sig:compact(V(mode == "Z")))
          if mode == "L" then
            local s0 = sig:eval(1e-9); local sInf = sig:eval(60)
            out:t("  x(0+) = " .. fmtC(ccln(s0)) .. ",  x(t) at large t ≈ " .. fmtC(ccln(sInf)))
          end
          out:plot({kind = "sig", sig = sig, label = "f" .. i})
        else out:e("f" .. i .. ": " .. tostring(sig)) end
      elseif v[i] and v[i] ~= "" then
        local node = P(ctx, v[i])
        local dt = isDTexpr(node, ctx)
        local ok, sig = pcall(toSig, ctx, node, dt)
        if ok then
          out:t("f" .. i .. " = " .. sig:compact(V(dt)))
          out:plot({kind = "sig", sig = sig, label = "f" .. i})
        else
          out:t("f" .. i .. ": numeric plot (" .. tostring(sig) .. ")")
          out:plot({kind = "fn", f = numFn(ctx, node, V(dt)), dt = dt, label = "f" .. i})
        end
      end
    end
    out:t("Press G / Menu > Graph to view.")
  end,
})
