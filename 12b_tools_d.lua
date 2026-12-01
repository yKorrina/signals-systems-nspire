-- ===================== TOOLS (part D) =====================
-- CT signal sampled at t = n Ts -> DT signal
local function sampleSig(X, Ts)
  local pieces = {}
  for _, pc in ipairs(X:pieces()) do
    local lo = (pc.lo == -INF) and -INF or math.ceil(pc.lo / Ts - 1e-9)
    local hi = (pc.hi == INF) and INF or math.ceil(pc.hi / Ts - 1e-9)
    if hi > lo then
      local S = {}
      for _, m in ipairs(pc.S) do S[#S + 1] = M(m.c * cx(Ts ^ m.k), m.k, cexp(m.s * Ts)) end
      pieces[#pieces + 1] = {lo = lo, hi = hi, S = S}
    end
  end
  return fromPieces(true, pieces)
end

addTool({
  name = "Sampling & aliasing",
  help = "x(t) (sum of sinusoids or any signal) sampled every Ts: Nyquist check, x[n] = x(nTs), aliased frequencies, ideal reconstruction.",
  fields = {{"x(t) =", "cos(2pi*3t)+sin(2pi*7t)"}, {"Ts (or fs=... )", "fs=10"}},
  run = function(v, ctx, out)
    local X = toSig(ctx, P(ctx, v[1]), false)
    local s2 = v[2]:gsub("%s", "")
    local Ts
    if s2:match("^fs=") then Ts = 1 / realof(evalN(P(ctx, s2:sub(4)), ctx.env), "fs")
    elseif s2:match("^ws=") or s2:match("^ωs=") then Ts = 2 * pi / realof(evalN(P(ctx, (s2:gsub("^.-=", ""))), ctx.env), "ws")
    else Ts = realof(evalN(P(ctx, (s2:gsub("^Ts=", ""))), ctx.env), "Ts") end
    local ws = 2 * pi / Ts
    out:h("Sampling rate")
    out:t("Ts = " .. fmtR(Ts) .. " s,  fs = 1/Ts = " .. fmtR(1 / Ts) .. " Hz,  ωs = 2π/Ts = " .. fmtR(ws) .. " rad/s")
    out:h("Signal content")
    out:t("x(t) = " .. X:compact("t"))
    local periodicLike = (#X.bp == 0 and #X.imps == 0)
    local wmax = 0
    local comps = {}
    if periodicLike then
      for _, m in ipairs(X.seg[1]) do
        if abs(m.s.re) < 1e-12 and m.k == 0 then
          wmax = math.max(wmax, abs(m.s.im))
          comps[#comps + 1] = m
        end
      end
      local fl = {}
      for _, m in ipairs(comps) do if m.s.im >= 0 then fl[#fl + 1] = "ω = " .. fmtR(m.s.im) .. " (f = " .. fmtR(m.s.im / (2 * pi)) .. " Hz)" end end
      out:t("Frequencies present: " .. table.concat(fl, ", "))
      out:t("Highest frequency ωmax = " .. fmtR(wmax) .. "  (fmax = " .. fmtR(wmax / (2 * pi)) .. " Hz)")
      out:h("Nyquist check")
      out:t("Need ωs > 2ωmax = " .. fmtR(2 * wmax) .. "  (Nyquist rate, fs > " .. fmtR(wmax / pi) .. " Hz)")
      if ws > 2 * wmax + 1e-9 then out:r("ωs = " .. fmtR(ws) .. " > " .. fmtR(2 * wmax) .. " → NO aliasing; x(t) recoverable")
      elseif abs(ws - 2 * wmax) < 1e-9 then out:r("ωs = 2ωmax exactly → borderline (sine terms at ωmax can vanish)")
      else out:r("ωs = " .. fmtR(ws) .. " < " .. fmtR(2 * wmax) .. " → ALIASING occurs") end
    else
      out:t("Signal is not a finite sum of sinusoids → not band-limited in general (check |X(jω)|).")
    end
    out:h("Sampled sequence x[n] = x(n·Ts)")
    local Xd = sampleSig(X, Ts)
    out:t("Replace t by n·" .. fmtR(Ts) .. ":  ω t → (ω·Ts) n = Ω n")
    out:r("x[n] = " .. Xd:compact("n"))
    out:plot({kind = "sig", sig = Xd, label = "x[n]"})
    out:plot({kind = "sig", sig = X, label = "x(t)"})
    if periodicLike and #comps > 0 then
      out:h("Digital frequencies and aliasing")
      local rec = {}
      for _, m in ipairs(comps) do
        local Om = m.s.im * Ts
        local Oa = Om - 2 * pi * round(Om / (2 * pi))
        if abs(Oa + pi) < 1e-9 then Oa = pi end
        if m.s.im >= 0 then
          out:t("ω = " .. fmtR(m.s.im) .. ": Ω = ω·Ts = " .. fmtR(Om) .. (abs(Om - Oa) > 1e-9 and (" ≡ " .. fmtR(Oa) .. " (subtract multiples of 2π)") or "") .. " → appears at ω = Ω/Ts = " .. fmtR(abs(Oa) / Ts) .. (abs(abs(Oa) / Ts - m.s.im) > 1e-9 and "  ← ALIASED" or ""))
        end
        rec[#rec + 1] = M(m.c, 0, cx(0, Oa / Ts))
      end
      for _, m in ipairs(X.seg[1]) do if isz(m.s) then rec[#rec + 1] = M(m.c, 0, 0) end end
      local R = newSig(false); R.seg = {mergeS(rec)}; R:normalize()
      out:h("Ideal reconstruction (low-pass, cutoff ωs/2 = " .. fmtR(ws / 2) .. ")")
      out:r("x_r(t) = " .. R:compact("t"))
      if ssub(R, X):isZero() then out:t("x_r(t) = x(t): perfect reconstruction") else out:t("x_r(t) ≠ x(t) because of aliasing") end
      out:plot({kind = "sig", sig = R, label = "reconstructed"})
    end
  end,
})

addTool({
  name = "Interconnected systems",
  help = "Cascade (series) or parallel LTI systems: h = h1*h2 or h1+h2, H = H1·H2 or H1+H2.",
  fields = {{"h1 =", "e^(-t)u(t)"}, {"h2 =", "e^(-2t)u(t)"}, {"cascade or parallel", "cascade"}},
  run = function(v, ctx, out)
    local n1, n2 = P(ctx, v[1]), P(ctx, v[2])
    local dt = isDTexpr(n1, ctx) or isDTexpr(n2, ctx)
    local var = V(dt)
    local H1, H2 = toSig(ctx, n1, dt), toSig(ctx, n2, dt)
    local par = v[3]:lower():find("par") ~= nil
    out:h(par and "Parallel connection" or "Cascade (series) connection")
    out:t(par and "Outputs add: y = x*h1 + x*h2 = x*(h1 + h2)  ⇒  h = h1 + h2" or "Output of system 1 feeds system 2: y = (x*h1)*h2 = x*(h1*h2)  ⇒  h = h1*h2 (order does not matter)")
    out:t(par and "Frequency domain: H = H1 + H2" or "Frequency domain: H = H1·H2  (convolution property)")
    local Hh
    if par then
      Hh = sadd(H1, H2)
      out:r("h = " .. Hh:compact(var))
      out:plot({kind = "sig", sig = Hh, label = "h"})
    else
      Hh = convSteps(H1, H2, out)
    end
    ltiProps(Hh, out)
    local ok, T = pcall(function() if dt then return dtTransform(Hh, "D") end return ctTransform(Hh, "F") end)
    if ok then
      local mode = dt and "D" or "F"
      out:h("Overall frequency response")
      out:r((dt and "H(e^(jΩ)) = " or "H(jω) = ") .. ftSumStr(T, {}, mode, dt))
    end
  end,
})

addTool({
  name = "Convolution property check",
  help = "Verify y = x*h two ways: direct convolution and inverse transform of X·H.",
  fields = {{"x =", "e^(-t)u(t)"}, {"h =", "e^(-t)u(t)"}},
  run = function(v, ctx, out)
    local nx, nh = P(ctx, v[1]), P(ctx, v[2])
    local dt = isDTexpr(nx, ctx) or isDTexpr(nh, ctx)
    local var = V(dt)
    local mode = dt and "D" or "F"
    local X, H = toSig(ctx, nx, dt), toSig(ctx, nh, dt)
    out:h("Method 1: direct convolution")
    local Y1 = convSteps(X, H, out)
    out:h("Method 2: transforms")
    local TX, IX, TH, IH
    if dt then TX, IX = dtTransform(X, "D"); TH, IH = dtTransform(H, "D")
    else TX, IX = ctTransform(X, "F"); TH, IH = ctTransform(H, "F") end
    local Xs, Hs = ftSumStr(TX, IX, mode, dt), ftSumStr(TH, IH, mode, dt)
    out:t("X = " .. Xs)
    out:t("H = " .. Hs)
    out:t("Y = X·H = (" .. Xs .. ")·(" .. Hs .. ")")
    local o2 = newOut()
    local ok, Y2 = pcall(inverseXform, "(" .. Xs .. ")*(" .. Hs .. ")", mode, ctx.env, nil, o2)
    for _, l in ipairs(o2.lines) do out.lines[#out.lines + 1] = l end
    if ok then
      out:r("Inverse transform: y = " .. Y2:compact(var))
      local same = ssub(Y1, Y2):isZero()
      out:r(same and "Both methods agree (OK)" or "Results differ (check impulses/ROC)")
    else
      out:e("Inverse step failed: " .. tostring(Y2))
    end
  end,
})

-- ===== Eigenfunction response =====
local function hEvalLimit(f, s0)
  local ok, v = pcall(f, s0)
  if ok and v and v.re == v.re and cabs(v) < 1e12 then return v, false end
  local e = 1e-6
  local a = f(s0 + e)
  local b = f(s0 - e)
  local c2 = f(s0 + cx(0, e))
  local v2 = (a + b) / 2
  return ccln(cx(round(v2.re * 1e6) / 1e6, round(v2.im * 1e6) / 1e6)), true
end
addTool({
  name = "Response to e^(st) / z^n inputs",
  help = "LTI eigenfunctions: x = Σ c e^(s t) (or c z^n) gives y = Σ c H(s) e^(s t). Give h, or H(s)=... / H(z)=... directly.",
  fields = {{"h(t), h[n], or H(s)=... / H(z)=...", "rect(t/2)"}, {"input x =", "1+cos(pi/2 t)-3sin(pi t)"}},
  run = function(v, ctx, out)
    local hsrc = v[1]
    local Hf, dt, Hdesc
    local lhs, rhs = splitEq(hsrc)
    local nx = P(ctx, v[2])
    if lhs and lhs:find("H") then
      dt = lhs:find("z") ~= nil
      local hn = parse(rhs)
      local var = dt and "z" or "s"
      Hf = function(s0) ctx.env.vars[var] = tocx(s0); return evalN(hn, ctx.env) end
      Hdesc = (dt and "H(z) = " or "H(s) = ") .. tostr(hn)
      out:h("System function")
      out:r(Hdesc)
    else
      local nh = P(ctx, hsrc)
      dt = isDTexpr(nh, ctx) or isDTexpr(nx, ctx)
      local Hs = toSig(ctx, nh, dt)
      out:h("Step 1: system function from h")
      out:t((dt and "h[n] = " or "h(t) = ") .. Hs:compact(V(dt)))
      out:t(dt and "H(z) = Σ h[n] z^(-n)" or "H(s) = ∫ h(t) e^(-st) dt")
      local T, I, roc, steps
      if dt then T, I, roc, steps = dtTransform(Hs, "Z") else T, I, roc, steps = ctTransform(Hs, "L") end
      for _, s in ipairs(steps) do out:t("  " .. s) end
      local main = ftSumStr(T, {}, dt and "Z" or "L", dt)
      if dt then main = main:gsub("Ω", "") end
      out:r((dt and "H(z) = " or "H(s) = ") .. main)
      if dt then
        out:t("ROC: " .. ((roc.lo > 0) and (fmtR(roc.lo) .. " < ") or "") .. "|z|" .. ((roc.hi < INF) and (" < " .. fmtR(roc.hi)) or ""))
      else
        out:t("ROC: " .. ((roc.lo > -INF) and (fmtR(roc.lo) .. " < ") or "") .. "Re{s}" .. ((roc.hi < INF) and (" < " .. fmtR(roc.hi)) or "") .. ((roc.lo == -INF and roc.hi == INF) and " (all s)" or ""):gsub("^ROC: Re{s} %(all s%)", "ROC: all s"))
      end
      Hf = function(s0) if dt then return dtEval(T, tocx(s0), true) end return ftEval(T, tocx(s0)) end
    end
    local X = toSig(ctx, nx, dt)
    local var = V(dt)
    out:h("Step 2: write x as a sum of " .. (dt and "z0^n" or "e^(st)") .. " terms")
    out:t("x = " .. X:compact(var))
    if #X.bp > 0 or #X.imps > 0 then error("input must be a sum of exponentials/sinusoids valid for all " .. var, 0) end
    out:t("Euler: cos θ = (e^(jθ) + e^(-jθ))/2,  sin θ = (e^(jθ) - e^(-jθ))/(2j)")
    local yS = {}
    out:h("Step 3: each term passes through as H(" .. (dt and "z0" or "s0") .. ")·(same exponential)")
    for _, m in ipairs(X.seg[1]) do
      if m.k > 0 then error("t^k terms are not eigenfunctions", 0) end
      local s0 = m.s
      local hv, lim = hEvalLimit(Hf, s0)
      local term = cmul(m.c, dt and ((near(s0, ONE)) and "1" or ("(" .. fmtC(s0) .. ")^n")) or (isz(s0) and "1" or expStr(s0, "t")))
      out:t("  " .. term .. ":  " .. (dt and "z0 = " or "s0 = ") .. fmtC(s0) .. ",  H = " .. fmtC(hv) .. (lim and "  (0/0 form: limit / L'Hôpital)" or ""))
      out:t("     → " .. ((cabs(m.c * hv) < 1e-12) and "0  (H = 0 blocks this term)" or "") .. ((cabs(m.c * hv) < 1e-12) and "" or cmul(m.c * hv, dt and ((near(s0, ONE)) and "1" or ("(" .. fmtC(s0) .. ")^n")) or (isz(s0) and "1" or expStr(s0, "t")))))
      yS[#yS + 1] = M(m.c * hv, 0, s0)
    end
    local Y = newSig(dt); Y.seg = {mergeS(yS, dt)}; Y:normalize()
    out:h("Step 4: add the outputs (linearity)")
    out:r((dt and "y[n] = " or "y(t) = ") .. Y:compact(var))
    out:plot({kind = "sig", sig = Y, label = "y"})
    out:plot({kind = "sig", sig = X, label = "x"})
  end,
})

-- ===== Modulation / multiplication property =====
addTool({
  name = "Modulation (x·p) spectrum",
  help = "W = spectrum of x·p. X given in W (Ω) or w (ω), p a sinusoid/exponential sum, or comb(N) for Σδ[n-kN].",
  fields = {{"X(e^jΩ) or X(jω) =", "tri(W/(pi/2))"}, {"p[n] or p(t) =", "cos(pi/2 n)"}},
  run = function(v, ctx, out)
    local xs = preprocess(v[1])
    local dt = xs:find("W") ~= nil or not xs:find("w")
    local fvar = dt and "W" or "w"
    local xn = parse(v[1])
    local function Xf(w)
      if dt then w = w - 2 * pi * floor((w + pi) / (2 * pi)) end
      ctx.env.vars[fvar] = cx(w)
      local ok, r = pcall(evalN, xn, ctx.env)
      if ok then return r end
      return ZERO
    end
    local comps = {}
    local ps = v[2]:gsub("%s", "")
    local N = ps:match("^comb%((%d+)%)$") or ps:match("^comb%[(%d+)%]$")
    out:h("Multiplication property")
    if dt then out:t("w[n] = x[n]p[n]  ⇒  W(e^(jΩ)) = (1/2π)∫[2π] X(e^(jθ))P(e^(j(Ω-θ)))dθ")
    else out:t("w(t) = x(t)p(t)  ⇒  W(jω) = (1/2π) X(jω) * P(jω)  (convolution in frequency)") end
    out:t("If p = Σ c_i e^(jω_i " .. (dt and "n" or "t") .. "), then P has impulses 2πc_i δ(·-ω_i) and W = Σ c_i X(shifted by ω_i)")
    if N then
      N = tonumber(N)
      out:h("p[n] = Σ δ[n - " .. N .. "k] (impulse train)")
      out:t("DT Fourier series of the impulse train: a_k = 1/" .. N .. " for all k")
      out:t("P(e^(jΩ)) = (2π/" .. N .. ")Σ δ(Ω - 2πk/" .. N .. ")")
      for k = 0, N - 1 do comps[#comps + 1] = {c = cx(1 / N), w = 2 * pi * k / N} end
    else
      local np = P(ctx, v[2])
      local Pg = toSig(ctx, np, dt)
      if #Pg.bp > 0 or #Pg.imps > 0 then error("p must be a sum of exponentials/sinusoids (or comb(N))", 0) end
      out:h("Write p with Euler")
      out:t("p = " .. Pg:compact(dt and "n" or "t"))
      for _, m in ipairs(Pg.seg[1]) do
        if m.k > 0 then error("p must be a sum of exponentials", 0) end
        local w = dt and carg(m.s) or m.s.im
        comps[#comps + 1] = {c = m.c, w = w}
      end
    end
    out:h("Result")
    local parts = {}
    for _, cp in ipairs(comps) do
      out:t("  " .. cmul(cp.c, dt and ("e^(j" .. expoArg(cp.w, "n") .. ")") or ("e^(j" .. expoArg(cp.w, "t") .. ")")) .. "  →  " .. cmul(cp.c, "X(shift by " .. fmtR(cp.w) .. ")"))
      local w = cp.w
      if dt then w = w - 2 * pi * round(w / (2 * pi)); if abs(w + pi) < 1e-9 then w = pi end end
      cp.w = w
      local arg = (abs(w) < 1e-12) and (dt and "Ω" or "ω") or ((dt and "Ω" or "ω") .. ((w > 0) and " - " or " + ") .. fmtR(abs(w)))
      local inner = (abs(w) < 1e-12) and (dt and "X(e^(jΩ))" or "X(jω)") or (dt and ("X(e^(j(" .. arg .. ")))") or ("X(j(" .. arg .. "))"))
      parts[#parts + 1] = cmul(cp.c, inner)
    end
    out:r((dt and "W(e^(jΩ)) = " or "W(jω) = ") .. joinsum(parts))
    out:t(dt and "(copies of X, shifted and scaled; W is 2π-periodic)" or "(copies of X, shifted and scaled)")
    local Wf = function(w)
      local s = ZERO
      for _, cp in ipairs(comps) do s = s + cp.c * Xf(w - cp.w) end
      return s
    end
    local allReal = true
    for _, w0 in ipairs({0.3, 1.1, 2.0, -0.7}) do if not isreal(Wf(w0), 1e-9) then allReal = false end end
    if not allReal then out:t("W is complex here: the graph shows the real part; the imaginary part is drawn in a second color") end
    for _, w0 in ipairs(dt and {0, pi / 4, pi / 2, 3 * pi / 4, pi} or {0, 1, 2, 4}) do
      out:t("  W at " .. fmtR(w0) .. " = " .. fmtC(ccln(Wf(w0))))
    end
    out:plot({kind = "fn", f = Wf, dt = false, label = "W", range = dt and {-pi, pi} or nil})
    out:plot({kind = "fn", f = Xf, dt = false, label = "X", range = dt and {-pi, pi} or nil})
  end,
})
