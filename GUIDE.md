# User Guide

## Getting started

1. Send `SignalsSystems.tns` to the calculator and open it.
2. The home screen lists everything. Arrow down to a tool and press enter, or just start typing to search.
3. Fill in the boxes and press enter. The answer shows up with the steps underneath.
4. Press esc to go back and change your input.

If you're not sure where to start, open **Example problems**, pick one, and look at how the input is written. You can edit it and run it again.

## Moving around

| Where | Keys |
|---|---|
| Home | up/down, enter to open, type letters to search |
| Input screen | tab or up/down to switch boxes, left/right to move the cursor, enter to solve, esc to go home |
| Results | up/down to scroll, left/right to jump a page, G for the graph, esc to edit |
| Graph | left/right to trace, up/down for the next plot, + and - to zoom, 4 6 8 2 to pan, A to reset, P for phase |

The menu key also has every tool, sorted into groups.

## Writing signals

Write things close to how you would on paper. Use parentheses for continuous time and brackets for discrete time.

```
e^(-2t)u(t)
3cos(5t+pi/2)
(1/2)^n u[n]
d(t-1) + 2d(t-2)      d is the impulse δ
rect(t/2)  tri(t)
(abs(t)<1)            1 when |t|<1, 0 otherwise
(0<=t)(t<2)           1 for 0 ≤ t < 2
t(u(t)-u(t-1))
```

Other things you can use:

- `j` or `i` for the imaginary unit, `pi`, `inf`
- `int(f, tau, a, b)` for an integral, `sum(f, k, a, b)` for a sum
- `der(x(t))` or `x'(t)` for a derivative
- `conv(f, g)` to convolve right inside an expression

For transforms, write `jw` for jω, `W` for Ω (so `e^(-jW)`), and `s` or `z` as usual.

## Definitions

The **Definitions** screen is where you name signals and constants once and reuse them everywhere. Put one per line:

```
x(t)=(t+2)(-2<=t)(t<0)+2(0<=t)(t<1)
h[n]=(1/2)^n u[n]
a=3
```

After that you can type `x(2t+1)`, `x(-t)u(t)`, `h[n-1]` or `e^(-a t)u(t)` in any tool. Loading an example may replace your definitions with the ones that example needs.

## The tools

**Signal analyzer:** Type any signal, like `x(2t+1)`. You get the simplified form, a piecewise listing, how the shift and scale move the graph, whether it's even or odd (with both parts), whether it's periodic, and its energy or power.

**Running integral / sum:** Finds ∫ from -∞ to t (or Σ up to n), interval by interval.

**Integral / sum evaluator:** Definite integral or sum between two limits. Impulses are handled by sifting.

**Convolution:** Enter x and h. It flips and shifts h, finds each overlap interval, and does each integral or sum term by term.

**System properties:** Enter something like `y(t)=x(t-1)+t x(t)` or `y[n]=x[-n]`. It checks memoryless, time-invariant, linear, causal, stable and invertible. Each one gets a reason, and when a property fails you get a counterexample.

**LTI system from h:** Give h (or the step response). It tells you if the system is causal, stable and memoryless, and finds the step response. If you also give an input it computes the output.

**Interconnected systems:** Cascade or parallel h1 and h2.

**Fourier transform, DTFT, Laplace, Z-transform:** Work out the transform piece by piece. Laplace and Z also give the ROC.

**Inverse transforms:** Enter X. It does partial fractions, shows the coefficient for each pole, and turns each term into a time signal. For inverse Laplace and Z you can give the ROC as `>2`, `<1/2`, `1/2<|z|<3`, `-2<Re(s)<-1`, `includes 1` (any point inside it), `stable`, `causal` or `anticausal`. The result starts with the ROC it used and says which poles give right-sided and left-sided terms. If what you typed crosses a pole, it tells you and lists the valid ROCs. If you leave it blank, it assumes the signal is causal and also lists the signal for every possible ROC.

When you type a fraction like `(1+z^-1)/(1-2z^-1)(1+3z^-1)`, everything after the `/` that's in brackets counts as the denominator. The first line of the result shows how your input was read.

**Laplace:** Besides X(s) and the ROC, it plots X(σ) on the real axis and |X(σ0 + jω)|. Put a value in the second box to pick σ0. A one-sided impulse train can be typed as `sum(d(t-n T),n,0,inf)`.

**Frequency response H:** Enter a differential or difference equation, like `y''+3y'+2y=x` or `y[n]-1/2y[n-1]=x[n]`, or a system like `y(t)=x(t)+x(t-1)`. You get H, its magnitude and phase, the impulse response, and the output for an input if you give one.

**Fourier series:** Give one period and the period length (or a periodic signal like `cos(2t)+sin(3t)` and leave the period blank). You get the general a_k as a formula in k, a table of a_k with magnitude and phase, Parseval, and the approximation using |k| ≤ K. The graph screens show the partial sum and stem plots of |a_k| and the phase.

**Response to e^(st) / z^n inputs:** Give h (or type `H(s)=...` directly) and an input made of exponentials and sinusoids, like `1+cos(pi/2 t)`. Each piece goes through as H at that frequency. If H is 0/0 at a point it takes the limit.

**Modulation:** Give X as a function of `W` (Ω) or `w` (ω), and p as a sinusoid or `comb(N)` for an impulse train every N samples. You get W as a sum of shifted copies of X, plus a plot.

**Sampling & aliasing:** Give x(t) and Ts (or `fs=10`). Shows the Nyquist check, x[n], which frequencies alias, and what an ideal reconstruction gives back.

**Convolution property check:** Solves the same convolution two ways (directly, and by multiplying transforms) and checks that they match.

**Complex numbers:** Converts between rectangular and polar form and shows the steps.

**System function H(s), H(z):** Give a differential or difference equation, an impulse response, or `H(s)=...` / `H(z)=...`. You get H as a ratio of polynomials, poles and zeros (with a pole-zero plot), every possible ROC with h for each one and whether it's causal and stable. Put `causal`, `stable`, `anticausal` or a ROC like `>2` in the second box to pick one. Give an input in the third box to get the output. It also works for things like echoes, `a d(t-T)+a^3 d(t-3T)`, where H isn't a ratio of polynomials. It finds the zeros and shows there are no poles.

**H(s) from poles & zeros:** Type the zeros and poles as lists, plus one extra fact like `h(0+)=5`, `H(0)=2` or `K=3`. It builds H, finds K (using the initial value theorem for `h(0+)`), runs the full system function analysis, and suggests an input that gives a bounded output when the system is unstable.

**Spectrum sketch:** For signals built from sincs, products, squares, convolutions and cosines, like `(sin(pi/2 n)/(pi n))^2` or `conv(x(t)^2, sin(4t)/(pi t))` after defining x. It goes step by step (sinc → rectangle, product → convolve the spectra, convolution → multiply, cosine → shifted copies) and gives the exact piecewise spectrum with a plot.

**Graph signals:** Plots up to three signals at once. You can also type `X(s)=...` or `X(z)=...` to plot the causal inverse transform, which helps with matching transforms to plots. For Laplace it also gives x(0+) and the final value.

## Reference tables

Transform pairs and properties (Laplace and Z with their ROCs, initial and final value theorems, symmetry), spectrum sketch rules, convolution rules, impulse rules, system property tests, trig identities, series and sampling, all in one place on the calculator. Search finds them too.

## When something goes wrong

- **"Unknown symbol":** a constant like `a` doesn't have a value yet. Add `a=2` (or whatever value) in Definitions.
- **"Not closed-form":** signals like sin(t)/t or Gaussians can't be solved exactly. The Fourier tool still gives numbers and a plot.
- **"is not defined":** you used `x(...)` or `h(...)` without defining it first.
- **Nothing seems to happen:** some tools, mainly system properties, can take a few seconds on the calculator.
