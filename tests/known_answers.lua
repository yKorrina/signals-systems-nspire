-- Checks a set of problems against answers worked out by hand.
-- Usage (from the repo root, after ./build.sh):
--   cat tests/stubs.lua dist/SignalsSystems.lua tests/known_answers.lua > /tmp/t.lua && lua5.1 /tmp/t.lua
local cases = {
  {"Z-transform", {"d[n]+2d[n-1]+2d[n-2]+d[n-3]"}, "X(z) = 1 + 2z^-1 + 2z^-2 + z^-3"},
  {"DTFT", {"(1/2)^n u[n]"}, "X(e^(jΩ)) = 1/(1 - (1/2)e^(-jΩ))"},
  {"DTFT", {"u[n-2]-u[n-6]"}, "X(e^(jΩ)) = e^(-j2Ω) + e^(-j3Ω) + e^(-j4Ω) + e^(-j5Ω)"},
  {"Fourier transform (CT)", {"e^(-2t)u(t)"}, "X(jω) = 1/(2 + jω)"},
  {"Laplace transform", {"e^(-t)u(t)"}, "X(s) = 1/(s + 1)"},
  {"Convolution", {"e^(-t)u(t)", "e^(-2t)u(t)"}, "y(t) = (e^(-t) - e^(-2t))u(t)"},
  {"Convolution", {"(1/2)^n u[n]", "(1/3)^n u[n]"}, "y[n] = (3·(1/2)^n - 2·(1/3)^n)u[n]"},
  {"Convolution", {"u(t)", "u(t)"}, "y(t) = t·u(t)"},
  {"Running integral / sum", {"e^(-t)u(t)"}, "y(t) = (1 - e^(-t))u(t)"},
  {"Running integral / sum", {"(1/2)^n u[n]"}, "y[n] = (2 - (1/2)^n)u[n]"},
  {"Inverse Fourier (CT)", {"1/((jw+1)(jw+2))"}, "x(t) = (e^(-t) - e^(-2t))u(t)"},
  {"Inverse Laplace", {"(s+1)/(s^2+2s+5)", ""}, "x(t) = e^(-t)cos(2t)u(t)"},
  {"Inverse Z", {"z/(z-1/2)", ""}, "x[n] = (1/2)^n·u[n]"},
  {"Inverse DTFT", {"1/((1-1/2e^(-jW))(1-1/3e^(-jW)))"}, "x[n] = (3·(1/2)^n - 2·(1/3)^n)u[n]"},
  {"Complex numbers", {"(3+j)/(1-j)"}, "Cartesian: 1 + j2"},
  {"Integral / sum evaluator", {"e^(-6abs(t))", "-inf", "inf"}, "∫[-∞→∞] f = 1/3"},
  {"System properties", {"y(t)=x(t-1)+x(t+1)"}, "Linear: YES   Causal: NO"},
  {"System properties", {"y[n]=x[n]u[n]"}, "Memoryless: YES   Time-inv: NO"},
  {"Frequency response H", {"y'+2y=x'+x", ""}, "H(jω) = Y(jω)/X(jω) = (jω + 1)/(jω + 2)"},
  {"Fourier series (CT/DT)", {"t(abs(t)<1)", "2", "3"}, "a_k = (j(1/π))·(-1)^k/k"},
  {"Fourier series (CT/DT)", {"e^(-t)(abs(t)<1)", "2", "3"}, "a_k = ((e - e^(-1))/2)·(-1)^k/(1 + jkπ)"},
  {"Fourier series (CT/DT)", {"t(abs(t)<1)", "2", "3"}, "x_3 = (2/(3π))sin(3πt) + (-1/π)sin(2πt) + (2/π)sin(πt)"},
  {"Response to e^(st) / z^n inputs", {"rect(t/2)", "1+cos(pi/2 t)-3sin(pi t)"}, "y(t) = (4/π)cos(πt/2) + 2"},
  {"Frequency response H", {"6y[n]-y[n-1]-y[n-2]=x[n]+x[n-1]", ""}, "h[n] = ((3/10)(1/2)^n - (2/15)(-1/3)^n)u[n]"},
  {"Frequency response H", {"y[n]+1/2y[n-1]=1/2x[n]+x[n-1]", "(1/2)^n u[n]"}, "y[n] = ((5/4)(1/2)^n - (3/4)(-1/2)^n)u[n]"},
  {"Inverse Laplace", {"(s+1)/((s+1)^2+9)", "<-1"}, "x(t) = -e^(-t)cos(3t)u(-t)"},
  {"Inverse Laplace", {"(s+2)/(s^2+7s+12)", "-4<x<-3"}, "x(t) = e^(-3t)u(-t) + 2e^(-4t)u(t)"},
  {"Laplace transform", {"e^(-2t)u(t)-e^(-t)u(-t)", ""}, "ROC: -2 < Re{s} < -1"},
  {"Z-transform", {"(-1/3)^n u[-n-2]"}, "X(z) = 9z^2/(1 + 3z)"},
  {"Z-transform", {"(1/2)^(n+1) u[n+3]"}, "X(z) = 4z^3/(1 - (1/2)z^-1)"},
  {"Inverse Z", {"(2-4z^-1)/(1+8/3z^-1-z^-2)", "1/3<x<3"}, "x[n] = -3·(-3)^n·u[-1 - n] - (1/3)^n·u[n]"},
  {"H(s) from poles & zeros", {"0", "-3, 2", "h(0+)=5", "s"}, "H(s) = 5s/(s^2 + s - 6)"},
  {"System function H(s), H(z)", {"y''+4y=x'", "causal", ""}, "h(t) = cos(2t)u(t)"},
  {"Frequency response H", {"y[n]-1/2y[n-1]=x[n-1]-3x[n]-x[n+1]", "cos(pi n)"}, "y[n] = -2·(-1)^n"},
  {"Frequency response H", {"y[n]=1/2x[n]+x[n-1]+1/2x[n-2]", ""}, "α = 1:  e^(jαΩ)H(e^(jΩ)) is real"},
  {"Inverse DTFT", {"(abs(W)>=pi/3)(abs(W)<=2pi/3)"}, "   = -sin(πn/3)/(πn) + sin(2πn/3)/(πn)   (sinc form)"},
  {"Spectrum sketch (products, sinc)", {"(sin(pi/2 n)/(pi n))^2"}, "  0 < Ω < π:  (-1/(2π))Ω + 1/2   (straight line from 1/2 to 0)"},
  {"Spectrum sketch (products, sinc)", {"conv((sin(3t)/(pi t))^2, sin(4t)/(pi t))"}, "  0 < ω < 4:  (-1/(2π))ω + 3/π   (straight line from 3/π to 1/π)"},
  {"System properties", {"y(t)=conv(x(t)^2, sin(4t)/(pi t))"}, "Memoryless: NO   Time-inv: YES"},
  {"Convolution", {"u(t)-u(t-1)", "u(t+1)+u(t)-2u(t-1)"}, "y(t) = (t + 1)u(t + 1) + (-3t + 3)u(t - 1) + (2t - 4)u(t - 2)"},
  {"Inverse Z", {"(-1-8z^-1)/(1-2z^-1)(1+3z^-1)", "includes 1"}, "x[n] = (2·2^n - (-3)^n)u[-1 - n]"},
  {"Inverse Z", {"(-1-8z^-1)/(1-2z^-1)(1+3z^-1)", "stable"}, "x[n] = (2·2^n - (-3)^n)u[-1 - n]"},
  {"Inverse Z", {"(-1-8z^-1)/(1-2z^-1)(1+3z^-1)", "|z|<2"}, "x[n] = (2·2^n - (-3)^n)u[-1 - n]"},
  {"Inverse Z", {"(-1-8z^-1)/(1-2z^-1)(1+3z^-1)", "2<|z|<3"}, "x[n] = -(-3)^n·u[-1 - n] - 2·2^n·u[n]"},
  {"Inverse Z", {"(-1-8z^-1)/(1-2z^-1)(1+3z^-1)", ""}, "x[n] = (-2·2^n + (-3)^n)u[n]"},
  {"Inverse Laplace", {"(s+3)/((s+1)(s-2))", "stable"}, "x(t) = -(5/3)e^(2t)u(-t) - (2/3)e^(-t)u(t)"},
  {"Convolution", {"2^n u[-n-1]", "d[n+1]-d[n-2]"}, "y[n] = (7/4)2^n·u[-2 - n] - (1/4)2^n[u[n + 1] - u[n - 2]]"},
  {"Convolution", {"2^n u[-n-1]", "(-1/3)^n u[n-1]"}, "y[n] = -(1/7)2^n·u[-n] - (1/7)(-1/3)^n·u[n - 1]"},
}
local bad = 0
for _, c in ipairs(cases) do
  local tool
  for _, t in ipairs(TOOLS) do if t.name == c[1] then tool = t end end
  local out = newOut()
  local vals = {}
  for k = 1, #tool.fields do vals[k] = c[2][k] or "" end
  pcall(tool.run, vals, buildCtx(""), out)
  local found, failedCheck = false, false
  for _, l in ipairs(out.lines) do
    if l.s == c[3] then found = true end
    if l.s:find("Check FAILED", 1, true) then failedCheck = true end
  end
  if not found or failedCheck then bad = bad + 1; print("FAIL: " .. c[1] .. "  " .. table.concat(c[2], " | ")) end
end
print(bad == 0 and ("all " .. #cases .. " known answers ok") or (bad .. " failed"))
