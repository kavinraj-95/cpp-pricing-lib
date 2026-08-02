# pricecore — C++17 Pricing Library

## Project context

Project: pricecore - a C++17 pricing library (Monte Carlo + Crank-Nicolson finite-difference solver with Rannacher startup for American options) exposed to Python via pybind11. The Handbook 01 Python reference implementation, used as the cross-validation oracle in Phase 7, is checked out at /home/kr95/Projects/Quant-Finance/volatility-surface-calibration.

## Target repository layout

```
pricecore/
  CLAUDE.md
  README.md                <- benchmark table, convergence plots, build instructions
  CMakeLists.txt
  docs/NUMERICS.md         <- every scheme/boundary/tolerance decision and its rationale
  include/pricecore/
    types.hpp              <- MarketInputs, ContractSpec, PriceResult (value + stderr + diagnostics)
    payoff.hpp             <- payoff functors: European call/put, digital, barrier
    analytic.hpp           <- Black-76 closed form + analytic Greeks (the oracle)
    rng.hpp                <- engine wrapper, normal transform, seeding policy
    mc.hpp                 <- Monte Carlo engine, antithetic + control variate
    fd.hpp                 <- Crank-Nicolson / Rannacher, Thomas solver, American via PSOR
    localvol.hpp           <- surface interpolant consumed from Handbook 01 output
  src/                     <- implementations
  tests/                   <- GoogleTest: unit, convergence, cross-validation
  bench/                   <- Google Benchmark
  python/
    bindings.cpp           <- pybind11 module
    pricecore/__init__.py
    validate_vs_python.py  <- cross-check against the Handbook 01 reference
  scripts/make_plots.py
  .github/workflows/ci.yml
```

---

## BUILD AND STYLE

- C++17. No compiler extensions. Warnings as errors: `-Wall -Wextra -Wpedantic -Werror`. Build types Debug and Release, and a RelWithDebInfo for profiling.
- Header-only where it is genuinely simpler; otherwise `.hpp`/`.cpp` pairs. No forward declarations of standard library types.
- No raw `new`/`delete`, no owning raw pointers, no C-style casts. Prefer value semantics and `std::span`/`std::vector` views over pointer-plus-length.
- Dependencies come in via CMake FetchContent with pinned tags only: GoogleTest, pybind11, Google Benchmark. Nothing else without asking me first. Do not add Boost.
- No templates unless there is a concrete second instantiation in this repo today. I would rather have two readable classes than one clever template I cannot explain in an interview.
- Every numerical routine's header carries: the equation it implements in LaTeX, the source citation, the assumed units and conventions, and its expected order of convergence.

## NUMERICAL CONVENTIONS

- All pricing in Black-76 forward form: inputs are forward, strike, time in years, volatility, discount factor. Spot and dividend yield never appear in the pricing core.
- `double` everywhere. No `float`. State any tolerance as a named constant with a comment explaining how it was chosen.
- No silent clamping, flooring or try/catch around numerics. If an input is invalid, throw a specific exception type with the offending values in the message.
- Every stochastic routine takes an explicit seed. No global RNG state, no time-based seeding.

## WORKING AGREEMENT

- When I give you a phase task, restate the acceptance criteria before writing code, and tell me if a criterion is wrong.
- Every numerical claim must be backed by a test that compares against an independent benchmark - a closed-form solution, a published reference value, or the Python reference implementation. "It compiles and returns a plausible number" is not evidence and I will reject it.
- If you need to choose a boundary condition, a grid stretching, a tolerance, or a scheme parameter, add a row to `docs/NUMERICS.md` (columns: id, choice, alternatives, why, failure mode if wrong) and reference the id in a comment.
- Build and run the tests before telling me a phase is complete, and paste the actual output.
