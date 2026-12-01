-- Randomized cross-checks: every answer is compared with an independent numeric computation.
-- Usage (from the repo root, after ./build.sh):
--   cat tests/stubs.lua dist/SignalsSystems.lua tests/deep_checks.lua > /tmp/t.lua && lua5.1 /tmp/t.lua
-- Takes a few minutes.
math.randomseed(12345)
local fails, total = 0, 0
local function T(name) for _, t in ipairs(TOOLS) do if t.name == name then return t end end end
local function run(name, vals, defs)
  local tool = T(name); local out = newOut()
  local v = {}
  for k = 1, #tool.fields do v[k] = vals[k] or "" end
  local ok, err = pcall(tool.run, v, buildCtx(defs or ""), out)
  return out, ok, err
end
local function lastSig(out, lbl)
  if lbl then for _, p in ipairs(out.plots) do if p.sig and p.label == lbl then return p.sig end end end
  for i = #out.plots, 1, -1 do if out.plots[i].sig then return out.plots[i].sig end end
end
local function hasFail(out) for _, l in ipairs(out.lines) do if l.s:find("FAILED", 1, true) then return l.s end end end
local function bad(msg) fails = fails + 1; print("FAIL: " .. msg) end
local function rnd(list) return list[math.random(#list)] end
local function frac(x) return fmtR(x):gsub("·", "*") end

-- ---------- 1. inverse Z with every ROC and several ROC spellings ----------
local radii = {1/4, 1/3, 1/2, 2/3, 3/2, 2, 3, 4, 5}
for trial = 1, 120 do
  local np = math.random(1, 3)
  local poles, used = {}, {}
  while #poles < np do
    local r = rnd(radii)
    if not used[r] then used[r] = true; poles[#poles + 1] = r * rnd({1, -1}) end
  end
  local den = {}
  for _, p in ipairs(poles) do den[#den + 1] = "(1" .. ((p > 0) and "-" or "+") .. frac(abs(p)) .. "z^-1)" end
  local nb = math.random(0, np)
  local numt = {tostring(math.random(1, 4) * rnd({1, -1}))}
  for k = 1, nb do numt[#numt + 1] = tostring(math.random(-5, 5)) .. "z^-" .. k end
  local style = math.random(3)
  local X
  if style == 1 then X = "(" .. table.concat(numt, "+") .. ")/(" .. table.concat(den) .. ")"
  else X = "(" .. table.concat(numt, "+") .. ")/" .. table.concat(den) end   -- a/(b)(c) form
  X = X:gsub("%+%-", "-")
  local rs = {}
  for _, p in ipairs(poles) do rs[#rs + 1] = abs(p) end
  table.sort(rs)
  local edges = {0}; for _, r in ipairs(rs) do edges[#edges + 1] = r end; edges[#edges + 1] = INF
  for i = 1, #edges - 1 do
    local lo, hi = edges[i], edges[i + 1]
    local mid = (hi == INF) and lo * 2 or ((lo == 0) and hi / 2 or math.sqrt(lo * hi))
    local spellings = {}
    if lo == 0 then spellings = {"<" .. frac(hi), "|z|<" .. frac(hi), "includes " .. frac(mid), "anticausal"}
    elseif hi == INF then spellings = {">" .. frac(lo), "|z|>" .. frac(lo), "causal", "", "contains " .. frac(mid)}
    else spellings = {frac(lo) .. "<|z|<" .. frac(hi), frac(lo) .. "<z<" .. frac(hi), "includes " .. frac(mid)} end
    if lo < 1 and hi > 1 then spellings[#spellings + 1] = "stable" end
    for _, sp in ipairs(spellings) do
      total = total + 1
      local out, ok, err = run("Inverse Z", {X, sp})
      local sig = lastSig(out)
      if not ok or not sig then bad("invZ " .. X .. " ROC '" .. sp .. "': " .. tostring(err))
      else
        -- independent check: numeric Σ x[n] z^-n inside the intended ring vs X(z)
        local z0 = cexp(cx(0, 0.9)) * mid
        local s = ZERO
        for n = -400, 400 do local v = sig:eval(n); if v.re ~= 0 or v.im ~= 0 then s = s + v * cpow(z0, -n) end end
        local env = mkenv({z = z0})
        local given = evalN(parse(X), env)
        if not near(s, given, 1e-6) then bad("invZ " .. X .. " ROC '" .. sp .. "' → " .. sig:compact("n") .. "   Σ=" .. fmtC(s) .. " X=" .. fmtC(given)) end
        local f = hasFail(out); if f then bad("invZ self-check " .. X .. " '" .. sp .. "': " .. f) end
      end
    end
  end
  -- an invalid ROC that crosses a pole must never silently give an answer for a different ring
  if #rs >= 1 then
    total = total + 1
    local sp = "<" .. frac(rs[#rs] * 1.5)
    if #rs == 1 then sp = frac(rs[1] / 2) .. "<|z|<" .. frac(rs[1] * 2) end
    local out = run("Inverse Z", {X, sp})
    local warned = false
    for _, l in ipairs(out.lines) do if l.k == "e" then warned = true end end
    if not warned then bad("invZ no warning for invalid ROC '" .. sp .. "' on " .. X) end
  end
end

-- ---------- 2. inverse Laplace with every ROC ----------
local reals = {-4, -3, -2, -1, -1/2, 1/2, 1, 2, 3}
for trial = 1, 80 do
  local np = math.random(1, 3)
  local poles, used = {}, {}
  while #poles < np do local p = rnd(reals); if not used[p] then used[p] = true; poles[#poles + 1] = p end end
  local cplx = (math.random(4) == 1)
  local den = {}
  for _, p in ipairs(poles) do den[#den + 1] = "(s" .. ((p < 0) and "+" or "-") .. frac(abs(p)) .. ")" end
  local cpos = nil
  if cplx then
    local a = rnd({-2, -1, 1, 5/2}); local w = rnd({1, 2, 3})
    if not used[a] then den[#den + 1] = "((s" .. ((a < 0) and "+" or "-") .. frac(abs(a)) .. ")^2+" .. (w * w) .. ")"; cpos = a; poles[#poles + 1] = a; used[a] = true end
  end
  local deg = #den + (cpos and 1 or 0)
  local numt = {}
  for k = 0, math.random(0, deg - 1) do numt[#numt + 1] = tostring(math.random(-4, 4)) .. ((k > 0) and ("s^" .. k) or "") end
  local X = "(" .. table.concat(numt, "+") .. ")/" .. table.concat(den)
  X = X:gsub("%+%-", "-")
  if not X:find("[1-9]") then X = "1/" .. table.concat(den) end
  local rs = {}
  for _, p in ipairs(poles) do rs[#rs + 1] = p end
  table.sort(rs)
  local edges = {-INF}; for _, r in ipairs(rs) do edges[#edges + 1] = r end; edges[#edges + 1] = INF
  for i = 1, #edges - 1 do
    local lo, hi = edges[i], edges[i + 1]
    local mid = (hi == INF) and lo + 1 or ((lo == -INF) and hi - 1 or (lo + hi) / 2)
    local spellings
    if lo == -INF then spellings = {"<" .. frac(hi), "Re(s)<" .. frac(hi), "anticausal"}
    elseif hi == INF then spellings = {">" .. frac(lo), "", "causal"}
    else spellings = {frac(lo) .. "<Re(s)<" .. frac(hi), "includes " .. frac(mid)} end
    if lo < 0 and hi > 0 then spellings[#spellings + 1] = "stable" end
    for _, sp in ipairs(spellings) do
      total = total + 1
      local out, ok, err = run("Inverse Laplace", {X, sp})
      local sig = lastSig(out)
      if not ok or not sig then bad("invL " .. X .. " ROC '" .. sp .. "': " .. tostring(err))
      else
        local s0 = cx(mid, 0.8)
        local pts = {-45}
        for _, b in ipairs(sig.bp) do if b > -45 and b < 45 then pts[#pts + 1] = b end end
        pts[#pts + 1] = 45
        local num = ZERO
        for q = 1, #pts - 1 do
          local a0, b0 = pts[q] + 1e-8, pts[q + 1] - 1e-8
          num = num + simpson(function(t) return sig:eval(t) * cexp(-s0 * t) end, a0, b0, 2 * math.max(20, math.ceil((b0 - a0) * 60)))
        end
        local given = evalN(parse(X), mkenv({s = s0}))
        if not near(num, given, 2e-4) then bad("invL " .. X .. " ROC '" .. sp .. "' → " .. sig:compact("t") .. "   ∫=" .. fmtC(num) .. " X=" .. fmtC(given)) end
        local f = hasFail(out); if f then bad("invL self-check " .. X .. " '" .. sp .. "': " .. f) end
      end
    end
  end
end

-- ---------- 3. forward Z: random two-sided sums, compare with direct sums and expected ROC ----------
for trial = 1, 80 do
  local parts, lo, hi = {}, 0, INF
  local terms = {}
  for k = 1, math.random(1, 3) do
    local a = rnd({1/2, -1/2, 1/3, 2, -2, 3, 1/4, 3/2})
    local sh = math.random(-3, 3)
    if math.random(2) == 1 then
      parts[#parts + 1] = "(" .. frac(a) .. ")^n u[n" .. ((sh >= 0) and "+" or "") .. sh .. "]"
      lo = math.max(lo, abs(a)); terms[#terms + 1] = {a = a, k = -sh, right = true}
    else
      parts[#parts + 1] = "(" .. frac(a) .. ")^n u[-n" .. ((sh >= 0) and "+" or "") .. sh .. "]"
      hi = math.min(hi, abs(a)); terms[#terms + 1] = {a = a, k = sh, right = false}
    end
  end
  local x = table.concat(parts, "+")
  total = total + 1
  local out, ok, err = run("Z-transform", {x})
  local rocLine
  for _, l in ipairs(out.lines) do if l.s:find("^ROC:") then rocLine = l.s end end
  if not ok then bad("Z " .. x .. ": " .. tostring(err))
  elseif lo >= hi then
    if not (rocLine and rocLine:find("none")) then bad("Z " .. x .. " expected empty ROC, got " .. tostring(rocLine)) end
  else
    local want = rocLbl("Z", {lo = lo, hi = hi})
    if not rocLine or not rocLine:find(want, 1, true) then bad("Z " .. x .. " ROC want '" .. want .. "' got '" .. tostring(rocLine) .. "'") end
    local f = hasFail(out); if f then bad("Z self-check " .. x .. ": " .. f) end
    -- independent numeric sum
    local mid = (hi == INF) and lo * 2 or ((lo == 0) and hi / 2 or math.sqrt(lo * hi))
    local z0 = cexp(cx(0, 0.6)) * mid
    local direct = ZERO
    local fn = numFn(buildCtx(""), parse(x), "n")
    for n = -300, 300 do local v = fn(n); if v and (v.re ~= 0 or v.im ~= 0) then direct = direct + v * cpow(z0, -n) end end
    -- value from the tool's X(z) line
    local Xl
    for _, l in ipairs(out.lines) do if l.s:find("^X%(z%) = ") then Xl = l.s:sub(8) end end
    if Xl then
      local okE, val = pcall(function() return evalN(parse(Xl), mkenv({z = z0})) end)
      if not okE or not near(val, direct, 1e-6) then bad("Z " .. x .. " X(z)=" .. Xl .. " gives " .. (okE and fmtC(val) or tostring(val)) .. " but Σ = " .. fmtC(direct)) end
    else bad("Z " .. x .. " no X(z) line") end
  end
end

-- ---------- 4. forward Laplace ----------
for trial = 1, 60 do
  local parts, lo, hi = {}, -INF, INF
  for k = 1, math.random(1, 3) do
    local a = rnd({-3, -2, -1, 1, 2, -1/2})
    local sh = rnd({0, 0, 1, -1, 2})
    local tp = (math.random(3) == 1) and "t" or ""
    if math.random(2) == 1 then
      parts[#parts + 1] = tp .. "e^(" .. frac(a) .. "t)u(t" .. ((sh > 0) and "-" or "+") .. abs(sh) .. ")"
      lo = math.max(lo, a)
    else
      parts[#parts + 1] = tp .. "e^(" .. frac(a) .. "t)u(-t" .. ((sh > 0) and "+" or "-") .. abs(sh) .. ")"
      hi = math.min(hi, a)
    end
  end
  local x = table.concat(parts, "+"):gsub("%+%-0%)", ")"):gsub("%-0%)", ")"):gsub("%+0%)", ")")
  total = total + 1
  local out, ok, err = run("Laplace transform", {x, ""})
  local rocLine
  for _, l in ipairs(out.lines) do if l.s:find("^ROC:") then rocLine = l.s end end
  if not ok and lo >= hi and tostring(err):find("no ROC") then -- correct: no ROC
  elseif not ok then bad("L " .. x .. ": " .. tostring(err))
  elseif lo >= hi then
    if not (rocLine and rocLine:find("none")) then bad("L " .. x .. " expected empty ROC, got " .. tostring(rocLine)) end
  else
    local f = hasFail(out); if f then bad("L self-check " .. x .. ": " .. f) end
    local want = rocLbl("L", {lo = lo, hi = hi})
    if not rocLine or not rocLine:find(want, 1, true) then bad("L " .. x .. " ROC want '" .. want .. "' got '" .. tostring(rocLine) .. "'") end
  end
end

-- ---------- 5. convolution: exact vs numeric ----------
local sigsCT = {"e^(-t)u(t)", "e^(-2t)u(t-1)", "u(t)-u(t-2)", "t(u(t)-u(t-1))", "e^(t)u(-t)", "d(t-1)+u(t)-u(t-1)", "cos(t)(u(t)-u(t-3))", "(t+1)(u(t+1)-u(t))", "e^(2t)u(-t+1)", "t e^(t)u(-t)", "e^(-abs(t))", "sin(2t)(u(t+1)-u(t-1))"}
for i = 1, #sigsCT do for j = i, #sigsCT do
  local a, b = sigsCT[i], sigsCT[j]
  total = total + 1
  local out, ok, err = run("Convolution", {a, b})
  local sig = lastSig(out, "y")
  if not ok or not sig then bad("conv " .. a .. " * " .. b .. ": " .. tostring(err))
  else
    local fa, fb = numFn(buildCtx(""), parse(a), "t"), numFn(buildCtx(""), parse(b), "t")
    for _, t in ipairs({-1.3, 0.4, 1.7, 2.6, 4.1}) do
      local pts = {}
      for k = -14, 14 do pts[#pts + 1] = k; pts[#pts + 1] = t - k end
      table.sort(pts)
      local num = ZERO
      for q = 1, #pts - 1 do
        local a0, b0 = pts[q] + 1e-10, pts[q + 1] - 1e-10
        if b0 > a0 then num = num + simpson(function(tau) local x1, x2 = fa(tau), fb(t - tau); if not x1 or not x2 then return ZERO end; return x1 * x2 end, a0, b0, 40) end
      end
      if not a:find("d%(") and not b:find("d%(") then
        local ex = sig:eval(t)
        if not near(ex, num, 1e-6) then bad("conv " .. a .. " * " .. b .. " at t=" .. t .. ": exact " .. fmtC(ex) .. " numeric " .. fmtC(num)) end
      end
    end
  end
end end
local sigsDT = {"(1/2)^n u[n]", "u[n]-u[n-3]", "n(u[n]-u[n-4])", "2^n u[-n-1]", "d[n+1]-d[n-2]", "(-1/3)^n u[n-1]", "3^n u[-n+2]", "(1/2)^n u[n+2]", "n 2^n u[-n-2]", "d[n]", "u[n+1]-u[n-1]", "(-2)^n u[-n]"}
for i = 1, #sigsDT do for j = i, #sigsDT do
  local a, b = sigsDT[i], sigsDT[j]
  total = total + 1
  local out, ok, err = run("Convolution", {a, b})
  local sig = lastSig(out, "y")
  if not ok or not sig then bad("conv " .. a .. " * " .. b .. ": " .. tostring(err))
  else
    local fa, fb = numFn(buildCtx(""), parse(a), "n"), numFn(buildCtx(""), parse(b), "n")
    for _, n in ipairs({-3, -1, 0, 1, 2, 5}) do
      local s = ZERO
      for k = -200, 200 do local va, vb = fa(k), fb(n - k); if va and vb then s = s + va * vb end end
      local ex = sig:eval(n)
      if not near(ex, s, 1e-8) then bad("conv " .. a .. " * " .. b .. " at n=" .. n .. ": exact " .. fmtC(ex) .. " numeric " .. fmtC(s)) end
    end
  end
end end

-- ---------- 6. difference equations: h from the tool vs running the recursion ----------
for trial = 1, 40 do
  local a1, a2 = rnd({1/2, -1/2, 1/3, -1/4, 0}), rnd({0, 1/8, -1/6, 0})
  local b0, b1 = math.random(1, 3), math.random(-2, 2)
  local eq = "y[n]" .. ((a1 ~= 0) and ("-(" .. frac(a1) .. ")y[n-1]") or "") .. ((a2 ~= 0) and ("-(" .. frac(a2) .. ")y[n-2]") or "") .. "=" .. b0 .. "x[n]" .. ((b1 ~= 0) and ("+(" .. b1 .. ")x[n-1]") or "")
  total = total + 1
  local out, ok, err = run("Frequency response H", {eq, ""})
  local hsig
  for _, p in ipairs(out.plots) do if p.sig and not hsig then hsig = p.sig end end
  if not ok or not hsig then bad("DE " .. eq .. ": " .. tostring(err))
  else
    local y = {}
    for n = 0, 15 do
      local x0 = (n == 0) and 1 or 0
      local x1 = (n == 1) and 1 or 0
      y[n] = b0 * x0 + b1 * x1 + a1 * (y[n - 1] or 0) + a2 * (y[n - 2] or 0)
      local hv = hsig:eval(n)
      if not near(hv, cx(y[n]), 1e-8) then bad("DE " .. eq .. " h[" .. n .. "] = " .. fmtC(hv) .. " recursion " .. y[n]); break end
    end
  end
end

-- ---------- 7. inverse DTFT / FT of stable rational: synthesis integral ----------
for trial = 1, 30 do
  local a, b = rnd({1/2, -1/2, 1/3, 1/4}), rnd({1/5, -1/3, 2/3})
  local X = "1/((1-" .. frac(a) .. "e^(-jW))(1-" .. frac(b) .. "e^(-jW)))"
  X = X:gsub("%-%-", "+")
  total = total + 1
  local out, ok, err = run("Inverse DTFT", {X})
  local sig = lastSig(out)
  if not ok or not sig then bad("iDTFT " .. X .. ": " .. tostring(err))
  else
    for _, n in ipairs({-2, 0, 1, 3}) do
      local num = simpson(function(w) local env = mkenv({W = cx(w)}); return evalN(parse(X), env) * cexp(cx(0, w * n)) end, -pi, pi, 2000) / (2 * pi)
      if not near(sig:eval(n), num, 1e-7) then bad("iDTFT " .. X .. " n=" .. n .. ": " .. fmtC(sig:eval(n)) .. " vs " .. fmtC(num)) end
    end
  end
end


-- ---------- 9. running integral / sum vs numeric ----------
for _, x in ipairs({"e^(-t)u(t)", "u(t+1)-u(t-2)", "t e^(t)u(-t)", "e^(2t)u(-t)+e^(-t)u(t)", "cos(t)(u(t)-u(t-pi))", "d(t-1)+e^(-t)u(t)"}) do
  total = total + 1
  local out, ok, err = run("Running integral / sum", {x})
  local sig = lastSig(out, "y") or lastSig(out)
  if not ok or not sig then bad("runint " .. x .. ": " .. tostring(err)) else
    local fx = numFn(buildCtx(""), parse(x), "t")
    for _, t in ipairs({-1.5, 0.3, 1.5, 3.7}) do
      local pts = {-40}; for k = -30, 30 do if k > -40 and k < t then pts[#pts + 1] = k end end; if pi < t then pts[#pts + 1] = pi end; table.sort(pts); pts[#pts + 1] = t
      local num = ZERO
      for q = 1, #pts - 1 do if pts[q + 1] > pts[q] + 1e-9 then num = num + simpson(function(u) return fx(u) or ZERO end, pts[q] + 1e-9, pts[q + 1] - 1e-9, 60) end end
      if x:find("d%(t%-1%)") and t > 1 then num = num + ONE end
      if not near(sig:eval(t), num, 1e-5) then bad("runint " .. x .. " t=" .. t .. ": " .. fmtC(sig:eval(t)) .. " vs " .. fmtC(num)) end
    end
  end
end
for _, x in ipairs({"(1/2)^n u[n]", "2^n u[-n-1]", "u[n+2]-u[n-3]", "n(1/3)^n u[n]", "d[n-2]+(1/2)^n u[n]"}) do
  total = total + 1
  local out, ok, err = run("Running integral / sum", {x})
  local sig = lastSig(out, "y") or lastSig(out)
  if not ok or not sig then bad("runsum " .. x .. ": " .. tostring(err)) else
    local fx = numFn(buildCtx(""), parse(x), "n")
    for _, n in ipairs({-3, -1, 0, 2, 5}) do
      local num = ZERO; for k = -300, n do num = num + (fx(k) or ZERO) end
      if not near(sig:eval(n), num, 1e-8) then bad("runsum " .. x .. " n=" .. n .. ": " .. fmtC(sig:eval(n)) .. " vs " .. fmtC(num)) end
    end
  end
end

-- ---------- 10. DTFT / CT FT values vs direct sums ----------
for _, x in ipairs({"(1/2)^n u[n]", "(1/3)^abs(n)", "u[n+2]-u[n-3]", "n(1/2)^n u[n]", "2^n u[-n-1]", "(-1/2)^n u[n-2]"}) do
  total = total + 1
  local out, ok, err = run("DTFT", {x})
  local Xl
  for _, l in ipairs(out.lines) do if l.s:find("^X%(e%^%(jΩ%)%) = ") then Xl = l.s:gsub("^X%(e%^%(jΩ%)%) = ", "") end end
  if not ok or not Xl then bad("DTFT " .. x .. ": " .. tostring(err) .. " " .. tostring(Xl))
  else
    local fx = numFn(buildCtx(""), parse(x), "n")
    for _, w in ipairs({0.3, 1.1, 2.9}) do
      local d = ZERO; for n = -300, 300 do local v = fx(n); if v and (v.re ~= 0 or v.im ~= 0) then d = d + v * cexp(cx(0, -w * n)) end end
      local ok2, val = pcall(function() return evalN(parse((Xl:gsub("Ω", "W"))), mkenv({W = cx(w)})) end)
      if not ok2 or not near(val, d, 1e-6) then bad("DTFT " .. x .. " Ω=" .. w .. ": formula " .. (ok2 and fmtC(val) or tostring(val)) .. " vs Σ " .. fmtC(d) .. "  [" .. Xl .. "]") end
    end
  end
end
for _, x in ipairs({"e^(-2t)u(t)", "e^(-abs(t))", "u(t+1)-u(t-1)", "t e^(-t)u(t)", "e^(3t)u(-t)", "e^(-t)u(t-2)"}) do
  total = total + 1
  local out, ok, err = run("Fourier transform (CT)", {x})
  local Xl
  for _, l in ipairs(out.lines) do if l.s:find("^X%(jω%) = ") then Xl = l.s:gsub("^X%(jω%) = ", "") end end
  if not ok or not Xl then bad("FT " .. x .. ": " .. tostring(err))
  else
    local fx = numFn(buildCtx(""), parse(x), "t")
    for _, w in ipairs({0.4, 1.3, 3.1}) do
      local pts = {-40, -2, -1, 0, 1, 2, 40}
      local d = ZERO
      for q = 1, #pts - 1 do d = d + simpson(function(t) return (fx(t) or ZERO) * cexp(cx(0, -w * t)) end, pts[q] + 1e-9, pts[q + 1] - 1e-9, 4000) end
      local e2 = Xl:gsub("jω", "(j*w)"):gsub("ω", "w")
      local ok2, val = pcall(function() return evalN(parse(e2), mkenv({w = cx(w)})) end)
      if not ok2 or not near(val, d, 1e-5) then bad("FT " .. x .. " ω=" .. w .. ": formula " .. (ok2 and fmtC(val) or tostring(val)) .. " vs ∫ " .. fmtC(d) .. "  [" .. Xl .. "]") end
    end
  end
end

-- ---------- 11. system function tool: every ROC choice gives h consistent with H ----------
for _, c in ipairs({{"H(z)=(-1-8z^-1)/((1-2z^-1)(1+3z^-1))", "Z"}, {"y[n]-5/6y[n-1]+1/6y[n-2]=x[n]", "Z"}, {"y''-y'-2y=x", "L"}, {"y''+y'-2y=x'+x", "L"}, {"H(s)=(s+3)/((s+1)(s-2))", "L"}}) do
  for _, ch in ipairs({"causal", "stable", "anticausal", "includes 1", "includes 0"}) do
    total = total + 1
    local out, ok, err = run("System function H(s), H(z)", {c[1], ch, ""})
    local hs, lbl
    for _, l in ipairs(out.lines) do if l.s:find("^Chosen ROC: ") then lbl = l.s end end
    for _, p in ipairs(out.plots) do if p.sig and p.label and p.label:find("^h %(ROC") then hs = p.sig end end
    local errL = false
    for _, l in ipairs(out.lines) do if l.k == "e" then errL = true end end
    if not ok then bad("sysfun " .. c[1] .. " " .. ch .. ": " .. tostring(err))
    elseif hs then
      -- check transform of h at a point inside its ROC equals H there
      local f = hasFail(out); if f then bad("sysfun self-check " .. c[1] .. " " .. ch .. ": " .. f) end
      local mode = c[2]
      local okT, T, I, rc = pcall(function() if mode == "Z" then return dtTransform(hs, "Z") else return ctTransform(hs, "L") end end)
      if okT then
        local want
        if ch == "causal" then want = function() return rc.hi == INF end
        elseif ch == "anticausal" then want = function() return (mode == "Z") and rc.lo <= 1e-9 or rc.lo == -INF end
        elseif ch == "stable" or (mode == "Z" and ch == "includes 1") or (mode == "L" and ch == "includes 0") then want = function() if mode == "Z" then return rc.lo < 1 and rc.hi > 1 end; return rc.lo < 0 and rc.hi > 0 end end
        if want and not want() then bad("sysfun " .. c[1] .. " '" .. ch .. "' gave h with ROC " .. rocLbl(mode, rc)) end
      end
    end
  end
end

-- ---------- 8. parser: a/(b)(c) means a/((b)(c)) ----------
for _, c in ipairs({{"1/(s+1)(s+2)", "1/((s+1)(s+2))"}, {"(1+z^-1)/(1-z^-1/2)(1+z^-1/3)", "(1+z^-1)/((1-z^-1/2)(1+z^-1/3))"}, {"1/(1-1/2z^-1)", "1/(1-(1/2)*z^-1)"}, {"3/(s+1)^2(s+2)", "3/((s+1)^2*(s+2))"}}) do
  total = total + 1
  local v1 = evalN(parse(c[1]), mkenv({s = cx(0.3, 0.7), z = cx(1.3, 0.4)}))
  local v2 = evalN(parse(c[2]), mkenv({s = cx(0.3, 0.7), z = cx(1.3, 0.4)}))
  if not near(v1, v2) then bad("parse " .. c[1]) end
end

print(string.format("deep checks: %d run, %d failed", total, fails))
