-- ===================== SPECTRUM SKETCH (products, convolutions, sinc) =====================
-- A spectrum object: {f = function(w) -> complex, sup = half-width of support (or INF), imps = {{c,w0}}}
local SPN = 240   -- grid size for numeric convolutions

local function specWrap(w, dt)
  if not dt then return w end
  return w - 2 * pi * floor((w + pi) / (2 * pi))
end

local function oneP(S)
  -- restrict a DT spectrum (as Sig in Ω) to one period [-π, π)
  local w = swindow(-pi, pi, false)
  local r = smul(S, w)
  local keep = {}
  for _, im in ipairs(S.imps) do if im.t0 >= -pi - 1e-9 and im.t0 < pi - 1e-9 then keep[#keep + 1] = im end end
  r.imps = keep
  return r:normalize()
end
local function specFromSig(sig, dt, out, label)
  local T, I
  if dt then T, I = dtTransform(sig, "D") else T, I = ctTransform(sig, "F") end
  local imps = {}
  for _, im in ipairs(I) do imps[#imps + 1] = {c = im.c, w0 = im.w0} end
  local sup = INF
  if #T == 0 then sup = 0 end
  -- exact Sig form when the transform is a sum of e^{-jωd} terms and impulses
  local S = nil
  local pure = true
  for _, t in ipairs(T) do if t.m ~= 0 then pure = false end end
  if pure then
    S = newSig(false)
    local mon = {}
    for _, t in ipairs(T) do mon[#mon + 1] = M(t.c, 0, cx(0, -t.d)) end
    S.seg = {mergeS(mon)}
    for _, im in ipairs(I) do S.imps[#S.imps + 1] = {c = im.c, t0 = im.w0, m = 0} end
    S:normalize()
    if dt then S = oneP(S) end
  end
  return {
    sig = S,
    f = function(w) if #T == 0 then return ZERO end; if dt then return dtEval(T, w) end; local ok, v = pcall(ftEval, T, cx(0, w)); if ok then return v end; return ftEval(T, cx(0, w + 1e-7)) end,
    sup = sup, imps = imps,
    str = ftSumStr(T, I, dt and "D" or "F", dt),
  }
end

-- numeric convolution of spectra: (1/2π) ∫ A(θ) B(w - θ) dθ
local function specConv(A, B, dt)
  local imps = {}
  -- impulse parts
  local res
  local lo, hi
  if dt then lo, hi = -pi, pi
  else
    local sa = (A.sup == INF) and 30 or A.sup
    local sb = (B.sup == INF) and 30 or B.sup
    lo, hi = -(sa + sb), sa + sb
  end
  local N = SPN
  local h = (hi - lo) / N
  local cache = {}
  local function grid(i) return lo + i * h end
  -- integration range for θ
  local tlo, thi
  if dt then tlo, thi = -pi, pi else
    local sa = (A.sup == INF) and 30 or A.sup
    tlo, thi = -sa, sa
  end
  local M = SPN
  local th = (thi - tlo) / M
  local Av = {}
  for k = 0, M do Av[k] = A.f(specWrap(tlo + k * th, dt)) end
  local vals = {}
  for i = 0, N do
    local w = grid(i)
    local s = ZERO
    for k = 0, M do
      local wt = (k == 0 or k == M) and 0.5 or 1
      local bv = B.f(specWrap(w - (tlo + k * th), dt))
      s = s + Av[k] * bv * wt
    end
    s = s * th / (2 * pi)
    for _, im in ipairs(A.imps) do s = s + im.c / (2 * pi) * B.f(specWrap(w - im.w0, dt)) end
    for _, im in ipairs(B.imps) do s = s + im.c / (2 * pi) * A.f(specWrap(w - im.w0, dt)) end
    vals[i] = s
  end
  local f = function(w)
    w = specWrap(w, dt)
    if w < lo or w > hi then return ZERO end
    local x = (w - lo) / h
    local i = floor(x)
    if i >= N then return vals[N] end
    local t = x - i
    return vals[i] * (1 - t) + vals[i + 1] * t
  end
  local sup = dt and pi or hi
  return {f = f, sup = sup, imps = {}}
end

-- build a spec object from a Sig (in ω)
local function fromS(S, dt)
  return {sig = S, sup = dt and pi or ((S.bp[#S.bp] and #S.seg[#S.seg] == 0 and #S.seg[1] == 0) and math.max(abs(S.bp[1]), abs(S.bp[#S.bp])) or INF),
    imps = (function() local r = {}; for _, im in ipairs(S.imps) do r[#r + 1] = {c = im.c, w0 = im.t0} end; return r end)(),
    f = function(w) w = specWrap(w, dt); return S:eval(w) end}
end
local function periodicExt(S)
  -- copies of a one-period DT spectrum at -2π, 0, 2π
  return sadd(sadd(S, S:compose(1, 2 * pi)), S:compose(1, -2 * pi))
end
local SEEN
local function specOf(node, ctx, dt, out, depth)
  depth = depth or 0
  local var = dt and "n" or "t"
  local wv = dt and "Ω" or "ω"
  local pad = string.rep("  ", depth)
  local key = tostr(node)
  if SEEN[key] then
    out:t(pad .. key .. ": spectrum found above")
    return SEEN[key]
  end
  local function done(S) SEEN[key] = S; return S end
  local k = node.k
  -- 1) exact signal class
  local ok, sig = pcall(toSig, ctx, node, dt)
  if ok then
    local ok2, S = pcall(specFromSig, sig, dt, out)
    if ok2 then
      out:t(pad .. key .. "  <->  " .. S.str .. "   (direct transform)")
      return done(S)
    end
  end
  -- 2) sinc: sin(W(v - v0)) / (c (v - v0))
  if k == "div" and node.a.k == "call" and node.a.name == "sin" then
    local a1, b1 = linearOf(node.a.args[1], var, ctx.env)
    local a2, b2 = linearOf(node.b, var, ctx.env)
    if a1 and a2 and abs(a2.re) > 1e-12 and abs(b1.re / a1.re - b2.re / a2.re) < 1e-9 then
      local W = abs(a1.re)
      local sgn = (a1.re > 0) and 1 or -1
      local v0 = -b2.re / a2.re
      local c = a2.re
      local scale = sgn * pi / c
      out:t(pad .. key .. ":  table pair sin(W" .. var .. ")/(π" .. var .. ") <-> 1 for |" .. wv .. "| < W" .. (dt and " (repeats every 2π)" or ""))
      if abs(scale - 1) > 1e-12 then out:t(pad .. "  scale factor " .. fmtR(scale) .. " (because of the constants in front)") end
      if abs(v0) > 1e-12 then out:t(pad .. "  time shift by " .. fmtR(v0) .. " → multiply by e^(-j" .. wv .. "·" .. fmtR(v0) .. ")") end
      out:t(pad .. "  → height " .. fmtR(scale) .. " for |" .. wv .. "| < " .. fmtR(W) .. ", 0 elsewhere")
      local S = fromPieces(false, {{lo = -W, hi = W, S = {M(scale, 0, cx(0, -v0))}}})
      return done(fromS(S, dt))
    end
  end
  local function lin(A, B, sg)
    if A.sig and B.sig then return fromS(sadd(A.sig, B.sig:scale(sg)), dt) end
    local imps = {}
    for _, im in ipairs(A.imps) do imps[#imps + 1] = im end
    for _, im in ipairs(B.imps) do imps[#imps + 1] = {c = im.c * sg, w0 = im.w0} end
    return {f = function(w) return A.f(w) + B.f(w) * sg end, sup = math.max(A.sup, B.sup), imps = imps}
  end
  local function scl(A, c)
    if A.sig then return fromS(A.sig:scale(c), dt) end
    local imps = {}
    for _, im in ipairs(A.imps) do imps[#imps + 1] = {c = im.c * c, w0 = im.w0} end
    return {f = function(w) return A.f(w) * c end, sup = A.sup, imps = imps}
  end
  if k == "add" or k == "sub" then
    out:t(pad .. "Linearity: transform each part of " .. key)
    return done(lin(specOf(node.a, ctx, dt, out, depth + 1), specOf(node.b, ctx, dt, out, depth + 1), (k == "sub") and -1 or 1))
  end
  if k == "neg" then return done(scl(specOf(node.a, ctx, dt, out, depth), -1)) end
  if k == "pow" then
    local ce = isconst(node.b, var, ctx.env)
    if ce and isint(ce.re) and ce.re >= 2 and ce.re <= 4 then
      out:t(pad .. key .. " = " .. tostr(node.a) .. " · " .. tostr(node.a) .. ((ce.re > 2) and " · ..." or "") .. "  (a square is a product)")
      local prod = node.a
      for _ = 2, round(ce.re) do prod = N("mul", {a = prod, b = node.a}) end
      return done(specOf(prod, ctx, dt, out, depth))
    end
  end
  if k == "div" then
    local cb = isconst(node.b, var, ctx.env)
    if cb then return done(scl(specOf(node.a, ctx, dt, out, depth), ONE / cb)) end
  end
  if k == "mul" then
    for _, pair in ipairs({{node.a, node.b}, {node.b, node.a}}) do
      local c = isconst(pair[1], var, ctx.env)
      if c then return done(scl(specOf(pair[2], ctx, dt, out, depth), c)) end
    end
    -- modulation by a sum of exponentials
    for _, pair in ipairs({{node.a, node.b}, {node.b, node.a}}) do
      local okp, Pg = pcall(toSig, ctx, pair[1], dt)
      if okp and #Pg.bp == 0 and #Pg.imps == 0 then
        local comps = {}
        local good = true
        for _, m in ipairs(Pg.seg[1]) do
          if m.k > 0 or (dt and abs(cabs(m.s) - 1) > 1e-9) or (not dt and abs(m.s.re) > 1e-12) then good = false end
          comps[#comps + 1] = {c = m.c, w = dt and carg(m.s) or m.s.im}
        end
        if good and #comps > 0 then
          out:t(pad .. key .. ": multiplying by " .. Pg:compact(var) .. " shifts copies of the spectrum (modulation):")
          local parts = {}
          for _, cp in ipairs(comps) do parts[#parts + 1] = cmul(cp.c, "S(" .. wv .. ((cp.w >= 0) and " - " or " + ") .. fmtR(abs(cp.w)) .. ")") end
          out:t(pad .. "  = " .. joinsum(parts) .. "   where S is the spectrum of " .. tostr(pair[2]))
          local A = specOf(pair[2], ctx, dt, out, depth + 1)
          if A.sig then
            local base = dt and periodicExt(A.sig) or A.sig
            local R = nil
            for _, cp in ipairs(comps) do
              local sh = base:compose(1, -cp.w):scale(cp.c)
              R = R and sadd(R, sh) or sh
            end
            if dt then R = oneP(R) end
            return done(fromS(R, dt))
          end
          local imps = {}
          for _, cp in ipairs(comps) do for _, im in ipairs(A.imps) do imps[#imps + 1] = {c = im.c * cp.c, w0 = im.w0 + cp.w} end end
          local sup = 0
          for _, cp in ipairs(comps) do sup = math.max(sup, abs(cp.w) + A.sup) end
          return done({f = function(w) local s0 = ZERO; for _, cp in ipairs(comps) do s0 = s0 + cp.c * A.f(specWrap(w - cp.w, dt)) end; return s0 end, sup = dt and pi or sup, imps = imps})
        end
      end
    end
    out:t(pad .. key .. ": multiplication property → (1/2π) × " .. (dt and "periodic convolution (over one 2π period)" or "convolution in ω") .. " of the two spectra")
    local A = specOf(node.a, ctx, dt, out, depth + 1)
    local B = specOf(node.b, ctx, dt, out, depth + 1)
    if A.sig and B.sig then
      local R
      if dt then
        R = oneP(sconv(oneP(A.sig), periodicExt(B.sig)):scale(1 / (2 * pi)))
      else
        R = sconv(A.sig, B.sig):scale(1 / (2 * pi))
      end
      out:t(pad .. "  (flip-and-slide in " .. wv .. ": two rectangles give a triangle or trapezoid; widths add)")
      return done(fromS(R, dt))
    end
    return done(specConv(A, B, dt))
  end
  if k == "call" and node.name == "conv" then
    out:t(pad .. key .. ": convolution property → multiply the two spectra")
    local A = specOf(node.args[1], ctx, dt, out, depth + 1)
    local B = specOf(node.args[2], ctx, dt, out, depth + 1)
    if A.sig and B.sig then
      local R = smul(A.sig, B.sig)
      if dt then R = oneP(R) end
      return done(fromS(R, dt))
    end
    local imps = {}
    for _, im in ipairs(A.imps) do imps[#imps + 1] = {c = im.c * B.f(im.w0), w0 = im.w0} end
    for _, im in ipairs(B.imps) do imps[#imps + 1] = {c = im.c * A.f(im.w0), w0 = im.w0} end
    return done({f = function(w) return A.f(w) * B.f(w) end, sup = math.min(A.sup, B.sup), imps = imps})
  end
  out:t(pad .. key .. ": no table pair, computing the transform numerically")
  local f = numFn(ctx, node, var)
  local cache = {}
  return done({
    f = function(w)
      local kk = string.format("%.6f", w)
      if cache[kk] then return cache[kk] end
      local s0 = ZERO
      if dt then for n = -300, 300 do local xv = f(n); if xv then s0 = s0 + xv * cexp(cx(0, -w * n)) end end
      else s0 = simpson(function(t) local xv = f(t); if not xv then return ZERO end; return xv * cexp(cx(0, -w * t)) end, -40, 40, 1600) end
      cache[kk] = s0
      return s0
    end, sup = INF, imps = {},
  })
end

-- describe a sampled real function as piecewise-linear segments
local function describePL(f, lo, hi, N)
  local xs, ys = {}, {}
  for i = 0, N do xs[i] = lo + (hi - lo) * i / N; ys[i] = f(xs[i]) end
  local h = (hi - lo) / N
  local bps = {0}
  for i = 1, N - 1 do
    local d2 = abs(ys[i + 1] - 2 * ys[i] + ys[i - 1])
    local scale = math.max(1e-9, abs(ys[i]) + abs(ys[i + 1] - ys[i]))
    if d2 > 1e-3 * math.max(1, scale) then bps[#bps + 1] = i end
  end
  bps[#bps + 1] = N
  -- merge consecutive breakpoint indices
  local m = {bps[1]}
  for i = 2, #bps do if bps[i] - m[#m] > 1 then m[#m + 1] = bps[i] else m[#m] = bps[i] end end
  local segs = {}
  for i = 1, #m - 1 do
    local a, b = m[i], m[i + 1]
    segs[#segs + 1] = {x1 = xs[a], x2 = xs[b], y1 = ys[a], y2 = ys[b]}
  end
  return segs
end
local function niceVal(x)
  local r = cln(round(x * 1e4) / 1e4)
  return fmtR(r)
end
local function niceW(x, dt)
  -- snap to multiples of π/12 (DT) or 0.05 (CT)
  if dt then
    local q = round(x / (pi / 12))
    if abs(x - q * pi / 12) < 0.04 then return fmtR(q * pi / 12) end
  else
    local q = round(x * 4) / 4
    if abs(x - q) < 0.06 then return fmtR(q) end
  end
  return decstr(cln(round(x * 100) / 100))
end

addTool({
  name = "Spectrum sketch (products, sinc)",
  help = "Fourier transform of products, squares, convolutions and modulated sinc signals, as a labeled sketch: e.g. (sin(pi/2 n)/(pi n))^2, conv(x(t)^2, sin(4t)/(pi t)).",
  fields = {{"x(t) or x[n] =", "(sin(pi/2 n)/(pi n))^2"}},
  run = function(v, ctx, out)
    local node = P(ctx, v[1])
    local dt = isDTexpr(node, ctx)
    local wv = dt and "Ω" or "ω"
    out:h("Build the spectrum step by step")
    SEEN = {}
    local S = specOf(node, ctx, dt, out, 0)
    local lo, hi
    if dt then lo, hi = -pi, pi else
      local s = (S.sup == INF) and 10 or math.max(1, S.sup * 1.25)
      lo, hi = -s, s
    end
    out:h("Sketch of " .. (dt and "X(e^(jΩ))" or "X(jω)") .. " for " .. fmtR(lo) .. " ≤ " .. wv .. " ≤ " .. fmtR(hi))
    local allReal = true
    for i = 0, 20 do local w = lo + (hi - lo) * i / 20; if not isreal(S.f(w), 1e-6) then allReal = false end end
    local fr = function(w) local z = S.f(w); return allReal and z.re or cabs(z) end
    if not allReal then out:t("(complex spectrum: the description below is for the magnitude)") end
    if S.sig then
      out:t("Exact piecewise form:")
      local Sg = S.sig
      for i2, seg in ipairs(Sg.seg) do
        local a, b = Sg.bp[i2 - 1] or -INF, Sg.bp[i2] or INF
        local A2, B2 = math.max(a, lo), math.min(b, hi)
        if B2 > A2 + 1e-12 then
          local ex = segStr(seg, wv, false)
          local v1, v2 = segEval(seg, A2, false), segEval(seg, B2, false)
          local isLin = true
          for _, m in ipairs(seg) do if m.k > 1 or not isz(m.s) then isLin = false end end
          local extra = ""
          if isLin and #seg > 0 and not near(v1, v2) then extra = "   (straight line from " .. fmtC(v1) .. " to " .. fmtC(v2) .. ")" end
          out:r("  " .. fmtR(A2) .. " < " .. wv .. " < " .. fmtR(B2) .. ":  " .. ex .. extra)
        end
      end
      for _, im in ipairs(Sg.imps) do out:r("  impulse " .. cmul(im.c, "δ(" .. shiftStr(wv, im.t0) .. ")")) end
      if #S.imps > 0 then S.imps = {} end
    end
    local segs = S.sig and {} or describePL(fr, lo, hi, 480)
    if #segs <= 14 then
      for _, sg in ipairs(segs) do
        local a, b = niceW(sg.x1, dt), niceW(sg.x2, dt)
        local y1, y2 = niceVal(sg.y1), niceVal(sg.y2)
        if y1 == y2 then out:t("  " .. a .. " < " .. wv .. " < " .. b .. ":  constant " .. y1)
        else out:t("  " .. a .. " < " .. wv .. " < " .. b .. ":  goes from " .. y1 .. " to " .. y2) end
      end
    end
    local key = dt and {0, pi / 6, pi / 4, pi / 3, pi / 2, 2 * pi / 3, 3 * pi / 4, pi} or {0, 1, 2, 3, 4, 5, 6, 8}
    local vals = {}
    for _, w in ipairs(key) do if w <= hi + 1e-9 then vals[#vals + 1] = wv .. "=" .. fmtR(w) .. ": " .. (S.sig and fmtR(cln(fr(w))) or niceVal(fr(w))) end end
    out:t("values: " .. table.concat(vals, ",  "))
    for _, im in ipairs(S.imps) do out:t("plus impulse " .. cmul(im.c, "δ(" .. wv .. " - " .. fmtR(im.w0) .. ")") .. (dt and " (and copies every 2π)" or "")) end
    if dt then out:t("(the spectrum repeats every 2π)") end
    out:plot({kind = "fn", f = function(w) return cx(fr(w)) end, dt = false, label = allReal and "spectrum" or "|spectrum|", range = {lo, hi}})
  end,
})
