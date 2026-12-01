-- ===================== SYSTEM FUNCTION H(s) / H(z) =====================
-- polynomial in q = z^-1 -> polynomial in z (multiply by z^deg)
local function qToZ(p)
  p = ptrim(p)
  local r = {n = p.n}
  for i = 0, p.n do r[i] = p[p.n - i] end
  return r
end
local function rootList(p)
  p = ptrim(p)
  if p.n == 0 then return {} end
  return rootGroups(proots(p))
end
local function pzStr(g, dt)
  local t = {}
  for _, x in ipairs(g) do t[#t + 1] = fmtC(x.p) .. ((x.m > 1) and (" (order " .. x.m .. ")") or "") end
  if #t == 0 then return "none" end
  return table.concat(t, ",  ")
end

-- returns {dt, N, D (in s or q), delays = {{c,d}} or nil, desc}
local function getH(ctx, src, out)
  local lhs, rhs = splitEq(src)
  local dt = src:find("%[") ~= nil or (lhs and lhs:find("z")) ~= nil
  if lhs and preprocess(lhs):gsub("%s", ""):match("^H%(") then
    -- direct H(s)= / H(z)=
    dt = lhs:find("z") ~= nil
    local mode = dt and "Z" or "L"
    local list = feList(parse(rhs), mode, ctx.env)
    out:t("Given " .. lhs .. " = " .. tostr(parse(rhs)))
    -- group by delay
    local groups = {}
    for _, e in ipairs(list) do
      local x = feCopy(e)
      if dt then absorbQ(x) end
      local g
      for _, gg in ipairs(groups) do if abs(gg.d - x.d) < 1e-12 then g = gg end end
      if not g then g = {d = x.d, items = {}}; groups[#groups + 1] = g end
      g.items[#g.items + 1] = x
    end
    if #groups == 1 then
      local E = listToElem(groups[1].items, mode)
      return {dt = dt, N = pscale(E.N, E.c), D = E.D, delay = groups[1].d}
    end
    -- several delays with a common rational factor
    local base = nil
    local dl = {}
    for _, g in ipairs(groups) do
      local E = listToElem(g.items, mode)
      local Nn, Dd = pscale(E.N, E.c), E.D
      if not base then base = {N = Nn, D = Dd} end
      -- ratio to base must be a constant
      local c = peval(Nn, cx(0.37, 0.21)) / peval(Dd, cx(0.37, 0.21)) / (peval(base.N, cx(0.37, 0.21)) / peval(base.D, cx(0.37, 0.21)))
      local c2 = peval(Nn, cx(-1.3, 0.8)) / peval(Dd, cx(-1.3, 0.8)) / (peval(base.N, cx(-1.3, 0.8)) / peval(base.D, cx(-1.3, 0.8)))
      if not near(c, c2, 1e-7) then error("delayed terms must share the same rational factor", 0) end
      dl[#dl + 1] = {c = ccln(c), d = g.d}
    end
    return {dt = dt, N = base.N, D = base.D, delays = dl}
  end
  if lhs and (preprocess(lhs):gsub("%s", "") ~= "y(t)" and preprocess(lhs):gsub("%s", "") ~= "y[n]") and (lhs:find("y") or rhs:find("y")) then
    -- differential / difference equation
    local A, B, sh = parseDE(lhs, rhs, dt, ctx.env)
    out:h("Step 1: transform the equation")
    if dt then
      out:t("Each delay y[n-k] → z^-k Y(z), x[n-k] → z^-k X(z)" .. ((sh < 0) and "  (advances were shifted to delays)" or ""))
      out:t("(" .. pstrQ(A, "Z") .. ")Y(z) = (" .. pstrQ(B, "Z") .. ")X(z)")
    else
      out:t("Each d^k/dt^k → s^k (zero initial conditions)")
      out:t("(" .. pstr(A, "s") .. ")Y(s) = (" .. pstr(B, "s") .. ")X(s)")
    end
    return {dt = dt, N = B, D = A, delay = 0}
  end
  -- impulse response h
  local hs = rhs or src
  local node = P(ctx, hs)
  dt = isDTexpr(node, ctx)
  local Hs = toSig(ctx, node, dt)
  out:h("Step 1: transform h")
  out:t((dt and "h[n] = " or "h(t) = ") .. Hs:compact(V(dt)))
  local T
  if dt then T = dtTransform(Hs, "Z") else T = ctTransform(Hs, "L") end
  if dt then
    local Nn, Dd, mp = combineDT(T)
    if mp ~= 0 then
      if mp > 0 then local sh2 = {n = mp}; for i = 0, mp do sh2[i] = ZERO end; sh2[mp] = ONE; Nn = pmul(Nn, sh2)
      else local sh2 = {n = -mp}; for i = 0, -mp do sh2[i] = ZERO end; sh2[-mp] = ONE; Dd = pmul(Dd, sh2) end
    end
    return {dt = true, N = Nn, D = Dd, delay = 0, h = Hs}
  end
  local g = combineFT(T)
  if #g == 1 then return {dt = false, N = g[1].N, D = g[1].D, delay = g[1].d, h = Hs} end
  -- non-rational: delays with common factor
  local base = g[1]
  local dl = {}
  for _, gg in ipairs(g) do
    local c = peval(gg.N, cx(0.37, 0.21)) / peval(gg.D, cx(0.37, 0.21)) / (peval(base.N, cx(0.37, 0.21)) / peval(base.D, cx(0.37, 0.21)))
    dl[#dl + 1] = {c = ccln(c), d = gg.d}
  end
  return {dt = false, N = base.N, D = base.D, delays = dl, h = Hs}
end

local function tidyH(H)
  if H.dt then
    local k = 0
    while k < H.N.n and k < H.D.n and cabs(H.N[k]) < 1e-14 and cabs(H.D[k]) < 1e-14 do k = k + 1 end
    if k > 0 then
      local function dn(p) local r = {n = p.n - k}; for i = 0, r.n do r[i] = p[i + k] end; return r end
      H.N, H.D = dn(H.N), dn(H.D)
    end
  end
  if H.delays and pdeg(H.N) == 0 and pdeg(H.D) == 0 then
    local c = H.N[0] / H.D[0]
    for _, d in ipairs(H.delays) do d.c = ccln(d.c * c) end
    H.N, H.D = pconst(1), pconst(1)
  end
  return H
end
local function hString(H)
  local mode = H.dt and "Z" or "L"
  local r = ratStr(H.N, H.D, mode)
  if H.delays then
    local parts = {}
    for _, d in ipairs(H.delays) do parts[#parts + 1] = cmul(d.c, (abs(d.d) < 1e-12) and "1" or ("e^(" .. expoArg(-d.d, "s") .. ")")) end
    local rs = (r == "1") and "" or ("·" .. ((r:find("[%+%-/]") and not r:find("^%(")) and ("[" .. r .. "]") or r))
    return "(" .. joinsum(parts) .. ")" .. rs
  end
  if H.delay and abs(H.delay) > 1e-12 then
    return (H.dt and ("z^" .. -H.delay) or ("e^(" .. expoArg(-H.delay, "s") .. ")")) .. "·" .. "[" .. r .. "]"
  end
  return r
end

addTool({
  name = "System function H(s), H(z)",
  help = "Give a differential/difference equation, h(t)/h[n], or H(s)=... / H(z)=... Finds poles, zeros, every ROC with h and causal/stable, H on the jω axis / unit circle, and outputs.",
  fields = {{"equation, h, or H(s)=/H(z)=", "y''-y'-2y=x"}, {"ROC choice: causal, stable, anticausal, >2 ... (blank = all)", ""}, {"input x (optional)", ""}},
  run = function(v, ctx, out)
    local H = tidyH(getH(ctx, v[1], out))
    local dt = H.dt
    local var = V(dt)
    local mode = dt and "Z" or "L"
    local sv = dt and "z" or "s"
    out:h("System function")
    out:r("H(" .. sv .. ") = " .. hString(H))
    -- poles and zeros
    local Nz, Dz = H.N, H.D
    if dt then
      -- in z: H = N(q)/D(q), q = 1/z. Multiply top and bottom by z^M
      local M = math.max(pdeg(H.N), pdeg(H.D))
      local function toZ(p)
        local r = {n = M}
        for i = 0, M do r[i] = ZERO end
        for i = 0, p.n do r[M - i] = p[i] end
        return ptrim(r)
      end
      Nz, Dz = toZ(H.N), toZ(H.D)
      out:t("Multiply top and bottom by z^" .. M .. " to get polynomials in z:")
      out:t("H(z) = (" .. pstr(Nz, "z") .. ")/(" .. pstr(Dz, "z") .. ")")
    end
    -- cancel common roots
    local zeros = rootList(Nz)
    local poles = rootList(Dz)
    local cancelled = {}
    for _, zq in ipairs(zeros) do
      for _, pp in ipairs(poles) do
        if near(zq.p, pp.p, 1e-6) and zq.m > 0 and pp.m > 0 then
          local k = math.min(zq.m, pp.m)
          zq.m = zq.m - k; pp.m = pp.m - k
          cancelled[#cancelled + 1] = fmtC(pp.p)
        end
      end
    end
    local function keep(g) local r = {}; for _, x in ipairs(g) do if x.m > 0 then r[#r + 1] = x end end; return r end
    zeros, poles = keep(zeros), keep(poles)
    if H.delays then
      -- zeros of Σ c_i e^{-s d_i}
      local dl = H.delays
      out:h("Zeros of the exponential part")
      if #dl == 2 then
        local c1, d1, c2, d2 = dl[1].c, dl[1].d, dl[2].c, dl[2].d
        local D = d2 - d1
        out:t(joinsum({cmul(c1, "e^(" .. expoArg(-d1, "s") .. ")"), cmul(c2, "e^(" .. expoArg(-d2, "s") .. ")")}) .. " = 0  ⇔  e^(" .. expoArg(D, "s") .. ") = " .. fmtC(-c2 / c1))
        local w = -c2 / c1
        local re = math.log(cabs(w)) / D
        local im0 = carg(w) / D
        local step = 2 * pi / abs(D)
        out:t("Take the log: " .. expoArg(D, "s") .. " = ln|" .. fmtC(w) .. "| + j(" .. fmtR(carg(w)) .. " + 2πk)")
        local stepS = fmtR(step); if stepS:find("/") then stepS = "(" .. stepS .. ")" end
        local imS = (abs(cln(im0)) < 1e-12) and ("j" .. stepS .. "·k") or ("j(" .. fmtR(cln(im0)) .. " + " .. stepS .. "·k)")
        out:r("zeros: s = " .. ((abs(cln(re)) < 1e-12) and "" or (fmtR(cln(re)) .. " + ")) .. imS .. ",  k = 0, ±1, ±2, ...")
        out:t("(infinitely many zeros on the vertical line Re{s} = " .. fmtR(cln(re)) .. ")")
        -- cancellation of a pole of the rational factor
        local still = {}
        for _, pp in ipairs(poles) do
          local val = c1 * cexp(-pp.p * d1) + c2 * cexp(-pp.p * d2)
          if cabs(val) < 1e-9 then out:t("The rational factor's pole at s = " .. fmtC(pp.p) .. " is cancelled by the zero there (0/0 → finite), so that point is neither a pole nor a zero (drop it from the zero list)")
          else still[#still + 1] = pp end
        end
        poles = still
      else
        out:t("(more than two exponentials: zeros are found numerically along the plot)")
      end
    end
    out:h("Poles and zeros")
    out:t("zeros: " .. ((H.delays and #zeros == 0) and "the exponential zeros above" or pzStr(zeros)))
    out:t("poles: " .. pzStr(poles))
    if #cancelled > 0 then out:t("(cancelled common factors at " .. table.concat(cancelled, ", ") .. ")") end
    if H.delays and #poles == 0 then out:t("1/H(s) is never 0 for finite s → NO poles; ROC = all s") end
    out:plot({kind = "pz", label = "pole-zero plot", poles = poles, zeros = zeros, dt = dt})
    -- ROC options
    local bounds = {}
    for _, pp in ipairs(poles) do
      local b = dt and cln(cabs(pp.p)) or cln(pp.p.re)
      local dup = false
      for _, x in ipairs(bounds) do if abs(x - b) < 1e-7 then dup = true end end
      if not dup then bounds[#bounds + 1] = b end
    end
    table.sort(bounds)
    local edges = {dt and 0 or -INF}
    for _, b in ipairs(bounds) do edges[#edges + 1] = b end
    edges[#edges + 1] = INF
    -- poles at infinity (DT): deg N > deg D in z → not causal
    local infPole = dt and (pdeg(Nz) > pdeg(Dz))
    if dt and infPole then out:t("Numerator degree in z > denominator degree → pole(s) at z = ∞ → the right-sided choice is NOT causal") end
    local opts = {}
    for i = 1, #edges - 1 do
      local lo, hi = edges[i], edges[i + 1]
      local o = {lo = lo, hi = hi}
      o.label = ((dt and lo > 0 or (not dt and lo > -INF)) and (fmtR(lo) .. " < ") or "") .. (dt and "|z|" or "Re{s}") .. ((hi < INF) and (" < " .. fmtR(hi)) or "")
      o.causal = (hi == INF) and not infPole
      if dt then o.stable = lo < 1 and hi > 1 else o.stable = lo < 0 and hi > 0 end
      if H.delays and #bounds == 0 then
        o.label = "all s"; o.stable = true
        local mind = INF
        for _, d in ipairs(H.delays) do mind = math.min(mind, d.d) end
        o.causal = mind >= -1e-12 and pdeg(H.D) >= pdeg(H.N)
      end
      opts[#opts + 1] = o
    end
    out:h("Possible ROCs")
    out:t("The ROC is a " .. (dt and "ring" or "vertical strip") .. " bounded by poles. Causal ⇔ ROC is to the " .. (dt and "outside of the outermost pole (and no pole at ∞)" or "right of the rightmost pole") .. ". Stable ⇔ ROC contains the " .. (dt and "unit circle |z| = 1" or "jω axis") .. ".")
    -- build H expression string for inverse transform
    local Hsrc
    if dt then Hsrc = "(" .. pstrQ(H.N, "Z") .. ")/(" .. pstrQ(H.D, "Z") .. ")"
    else Hsrc = "(" .. pstr(H.N, "s") .. ")/(" .. pstr(H.D, "s") .. ")" end
    if H.delays then
      local parts = {}
      for _, d in ipairs(H.delays) do parts[#parts + 1] = "(" .. fmtC(d.c) .. ")*e^(" .. (-d.d) .. "*s)" end
      Hsrc = "(" .. table.concat(parts, "+") .. ")*" .. Hsrc
    elseif H.delay and abs(H.delay) > 1e-12 then
      Hsrc = Hsrc .. (dt and ("*z^(" .. (-H.delay) .. ")") or ("*e^(" .. (-H.delay) .. "*s)"))
    end
    Hsrc = Hsrc:gsub("·", "*")
    for _, o in ipairs(opts) do
      local o2 = newOut()
      local ok, hsig = pcall(inverseXform, Hsrc, mode, ctx.env, {lo = o.lo, hi = o.hi}, o2)
      o.h = ok and hsig or nil
      if o.h then
        local nonc = false
        for i2, S in ipairs(o.h.seg) do if #S > 0 and (o.h.bp[i2 - 1] or -INF) < 0 then nonc = true end end
        for _, im in ipairs(o.h.imps) do if im.t0 < -1e-12 then nonc = true end end
        o.causal = not nonc
      end
      out:t("ROC " .. o.label .. ":  causal " .. (o.causal and "YES" or "NO") .. ",  stable " .. (o.stable and "YES" or "NO"))
      if o.h then out:r("   h" .. (dt and "[n]" or "(t)") .. " = " .. o.h:compact(var)) else out:t("   (" .. tostring(hsig) .. ")") end
    end
    -- selected ROC
    local choice = (v[2] or ""):lower():gsub("%s", "")
    local sel = nil
    if choice ~= "" then
      if choice:find("^caus") then for _, o in ipairs(opts) do if o.causal then sel = o end end
      elseif choice:find("^stab") then for _, o in ipairs(opts) do if o.stable then sel = o end end
      elseif choice:find("^anti") or choice:find("^left") then sel = opts[1]
      elseif choice:find("neither") then for _, o in ipairs(opts) do if not o.causal and not o.stable then sel = o end end
      else
        local okB, r, note, warn = pcall(resolveROC, v[2], dt and "Z" or "L", bounds, ctx.env)
        if okB and r then
          for _, o in ipairs(opts) do if abs(o.lo - r.lo) < 1e-6 and (o.hi == r.hi or abs(o.hi - r.hi) < 1e-6) then sel = o end end
          if note then if warn then out:e(note) else out:t("(" .. note .. ")") end end
        elseif okB and note then out:e("ROC problem: " .. note) end
      end
      if not sel then out:e("No ROC matches '" .. v[2] .. "' (e.g. a causal AND stable choice may not exist)") end
    end
    if not sel and #opts == 1 then sel = opts[1] end
    if sel then
      out:h("Chosen ROC: " .. sel.label)
      out:t("causal: " .. (sel.causal and "YES" or "NO") .. ",  stable: " .. (sel.stable and "YES" or "NO"))
      if sel.h then
        out:r("h" .. (dt and "[n]" or "(t)") .. " = " .. sel.h:compact(var))
        out:plot({kind = "sig", sig = sel.h, label = "h (ROC " .. sel.label .. ")"})
        if not dt and sel.causal and not H.delays then
          local dN, dD = pdeg(H.N), pdeg(H.D)
          out:h("Initial / final value (causal h)")
          if dD - dN == 1 then out:t("h(0+) = lim s→∞ s·H(s) = " .. fmtC(H.N[dN] / H.D[dD]) .. "  (initial value theorem)")
          elseif dD - dN > 1 then out:t("h(0+) = lim s→∞ s·H(s) = 0")
          else out:t("deg N ≥ deg D: h has an impulse at t = 0, initial value theorem does not apply") end
        end
      end
      if sel.stable then
        out:t((dt and "Unit circle" or "jω axis") .. " is in the ROC → frequency response exists: H(" .. (dt and "e^(jΩ)" or "jω") .. ") = H(" .. sv .. ") at " .. sv .. " = " .. (dt and "e^(jΩ)" or "jω"))
      else
        out:t("ROC does not contain the " .. (dt and "unit circle" or "jω axis") .. " → no (ordinary) frequency response")
      end
      if v[3] and v[3] ~= "" and sel.h then
        out:h("Output for x = " .. v[3])
        local X = toSig(ctx, P(ctx, v[3]), dt)
        local eig = (#X.bp == 0 and #X.imps == 0)
        if eig then for _, m in ipairs(X.seg[1]) do if m.k > 0 then eig = false end end end
        local Y
        if eig then
          out:t("x is a sum of exponentials → y = Σ c·H(s0)·e^(s0 " .. var .. ")  (s0 must be in the ROC)")
          local yS = {}
          for _, m in ipairs(X.seg[1]) do
            local s0 = m.s
            local ok, hv = pcall(function()
              if dt then return peval(Nz, s0) / peval(Dz, s0) end
              local val = peval(H.N, s0) / peval(H.D, s0)
              if H.delays then local e = ZERO; for _, d in ipairs(H.delays) do e = e + d.c * cexp(-s0 * d.d) end; val = val * e
              elseif H.delay then val = val * cexp(-s0 * H.delay) end
              return val
            end)
            if not ok then error("input frequency hits a pole", 0) end
            out:t("  " .. sv .. "0 = " .. fmtC(s0) .. ":  H = " .. fmtC(hv) .. "  (|H| = " .. fmtR(cabs(hv)) .. ", ∠H = " .. fmtR(carg(hv)) .. ")")
            yS[#yS + 1] = M(m.c * hv, 0, s0)
          end
          Y = newSig(dt); Y.seg = {mergeS(yS, dt)}; Y:normalize()
          for _, m in ipairs(Y.seg[1]) do
            local w = dt and carg(m.s) or m.s.im
            if w > 1e-12 and (dt and abs(cabs(m.s) - 1) < 1e-9 or (not dt and abs(m.s.re) < 1e-12)) then
              out:t("  ω0 = " .. fmtR(w) .. " part: " .. cmul(cx(2 * cabs(m.c)), "cos(" .. expoArg(w, var) .. ((carg(m.c) >= 0) and " + " or " - ") .. fmtR(abs(carg(m.c))) .. ")") .. "   (amplitude |H|·A, phase shifted by ∠H)")
            end
          end
        else
          out:t("y = x * h (convolution); impulses just shift and scale h")
          Y = sconv(X, sel.h)
        end
        out:r("y" .. (dt and "[n]" or "(t)") .. " = " .. Y:compact(var))
        out:plot({kind = "sig", sig = Y, label = "y"})
      end
    end
  end,
})

addTool({
  name = "H(s) from poles & zeros",
  help = "Build H(s) or H(z) from poles, zeros and one condition (gain K, H(0)=..., or h(0+)=... with the initial value theorem).",
  fields = {{"zeros (comma list)", "0"}, {"poles (comma list)", "-3, 2"}, {"condition: K=..., H(0)=..., h(0+)=...", "h(0+)=5"}, {"s or z", "s"}},
  run = function(v, ctx, out)
    local dt = (v[4] or "s"):find("z") ~= nil
    local sv = dt and "z" or "s"
    local function list(s)
      local r = {}
      for item in (s .. ","):gmatch("([^,]*),") do
        item = item:gsub("^%s+", ""):gsub("%s+$", "")
        if item ~= "" then r[#r + 1] = evalN(parse(item), ctx.env) end
      end
      return r
    end
    local Z, Pp = list(v[1]), list(v[2])
    local N, D = pconst(1), pconst(1)
    for _, z in ipairs(Z) do N = pmul(N, pnew({-z, 1})) end
    for _, p in ipairs(Pp) do D = pmul(D, pnew({-p, 1})) end
    out:h("Shape from poles and zeros")
    local zs, ps = {}, {}
    for _, z in ipairs(Z) do zs[#zs + 1] = isz(z) and sv or ("(" .. sv .. ((z.re > 0 or (z.re == 0 and z.im > 0)) and " - " or " + ") .. fmtC(z):gsub("^%-", "") .. ")") end
    for _, p in ipairs(Pp) do ps[#ps + 1] = isz(p) and sv or ("(" .. sv .. ((p.re > 0 or (p.re == 0 and p.im > 0)) and " - " or " + ") .. fmtC(p):gsub("^%-", "") .. ")") end
    out:t("H(" .. sv .. ") = K·" .. ((#zs > 0) and table.concat(zs, "") or "1") .. "/" .. ((#ps > 0) and table.concat(ps, "") or "1"))
    out:t("   = K·(" .. pstr(N, sv) .. ")/(" .. pstr(D, sv) .. ")")
    local cond = preprocess(v[3] or ""):gsub("%s", "")
    local K
    local lhs, rhs = splitEq(cond)
    if not lhs then error("give a condition like K=2, H(0)=1 or h(0+)=5", 0) end
    local val = evalN(parse(rhs), ctx.env)
    out:h("Find K")
    if lhs == "K" or lhs == "k" then K = val; out:t("K given: K = " .. fmtC(K))
    elseif lhs:match("^h%(0%+?%)$") then
      local dN, dD = pdeg(N), pdeg(D)
      out:t("Initial value theorem (causal h, no impulse at 0): h(0+) = lim " .. sv .. "→∞ " .. sv .. "·H(" .. sv .. ")")
      out:t(sv .. "·H = K·" .. sv .. "·(" .. pstr(N, sv) .. ")/(" .. pstr(D, sv) .. "): degree " .. (dN + 1) .. " over degree " .. dD)
      if dD == dN + 1 then
        out:t("Same degree → the limit is K·(leading coefficients) = K·" .. fmtC(N[dN] / D[dD]))
        K = val / (N[dN] / D[dD])
        out:t("K·" .. fmtC(N[dN] / D[dD]) .. " = " .. fmtC(val) .. "  ⇒  K = " .. fmtC(K))
      elseif dD > dN + 1 then error("h(0+) is always 0 for these poles/zeros, so it cannot equal " .. fmtC(val), 0)
      else error("h has an impulse at 0 (numerator degree too high), initial value theorem does not apply", 0) end
    elseif lhs:match("^H%(") then
      local at = evalN(parse(lhs:match("^H%((.*)%)$")), ctx.env)
      local base = peval(N, at) / peval(D, at)
      K = val / base
      out:t("H(" .. fmtC(at) .. ") = K·" .. fmtC(base) .. " = " .. fmtC(val) .. "  ⇒  K = " .. fmtC(K))
    else error("unknown condition " .. lhs, 0) end
    N = pscale(N, K)
    local mode = dt and "Z" or "L"
    out:h("Result")
    out:r("H(" .. sv .. ") = " .. ratStr(N, D, "L"):gsub("s", sv))
    -- hand off to system function analysis
    local Hs = "H(" .. sv .. ")=(" .. pstr(N, sv):gsub("·", "*") .. ")/(" .. pstr(D, sv):gsub("·", "*") .. ")"
    local tool
    for _, t in ipairs(TOOLS) do if t.name == "System function H(s), H(z)" then tool = t end end
    out:h("Analysis of this H")
    tool.run({Hs, "causal", ""}, ctx, out)
    -- bounded output suggestion
    local unstable = {}
    for _, p in ipairs(Pp) do if (not dt and p.re >= -1e-12) or (dt and cabs(p) >= 1 - 1e-12) then unstable[#unstable + 1] = p end end
    if #unstable > 0 and not dt then
      out:h("An input that gives a bounded output")
      local XN = pconst(1)
      for _, p in ipairs(unstable) do XN = pmul(XN, pnew({-p, 1})) end
      local XD = pconst(1)
      for _ = 1, #unstable + 1 do XD = pmul(XD, pnew({1, 1})) end
      out:t("Put zeros of X(s) on the unstable poles " .. (function() local t = {}; for _, p in ipairs(unstable) do t[#t + 1] = fmtC(p) end; return table.concat(t, ", ") end)() .. " so they cancel in Y = X·H:")
      local xs = "(" .. pstr(XN, "s") .. ")/(" .. pstr(XD, "s") .. ")"
      out:t("X(s) = " .. xs .. "   (extra poles at s = -1 keep everything stable)")
      local o2 = newOut()
      local ok, xsig = pcall(inverseXform, xs:gsub("·", "*"), "L", ctx.env, nil, o2)
      if ok then out:r("x(t) = " .. xsig:compact("t")) end
      local Y = "(" .. xs:gsub("·", "*") .. ")*(" .. pstr(N, "s"):gsub("·", "*") .. ")/(" .. pstr(D, "s"):gsub("·", "*") .. ")"
      local ok2, ysig = pcall(inverseXform, Y, "L", ctx.env, nil, newOut())
      if ok2 then out:t("then y(t) = " .. ysig:compact("t") .. "  (all poles in the left half-plane → bounded)") end
    end
  end,
})
