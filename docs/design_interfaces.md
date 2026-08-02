# Design note — core interfaces (Phase 1)

Headers only. No implementations exist yet. Numerical choices and their defaults are in
[NUMERICS.md](NUMERICS.md); this note covers the *shape* of the interface and the three
questions the phase asks explicitly.

---

## 1. The polymorphism decision (point 3)

**Recommendation: plain free functions with per-engine configuration structs, no
inheritance and no templates.**

The two engines do not share an abstraction, so giving them a common base class would
encode a relationship that does not exist. Monte Carlo consumes a whole *path* and can
price anything you can evaluate along one, but it cannot price American exercise without a
different algorithm (Longstaff–Schwartz regression) that has a different bias structure and
a different error estimate. The finite-difference solver consumes a *backward operator on a
state grid*; it prices American exercise naturally as an obstacle problem, and it cannot
price anything whose value depends on a path functional that is not recoverable from the
current state. Those domains overlap without either containing the other, so an
`Engine::price(contract, market)` base class would be a promise that half its
implementations keep by throwing `"unsupported"` at runtime — an interface that type-checks
and lies. The configuration structs are also genuinely disjoint (`replications`, `seed`,
`antithetic`, `control_variate` versus `theta`, `rannacher_half_steps`,
`boundary`, `american_method`), so a common base would additionally force either a fat union
of every knob or a downcast at every call site. Templates were considered and rejected under
CLAUDE.md's rule: there is no second instantiation in this repo today, static polymorphism
would buy dispatch we do not need, and it would put both engines in headers and their
compile errors in the caller's face. The cost of free functions is that a caller who wants
to *choose* an engine at runtime writes a `switch` — which is three lines, lives in the
caller where the choice actually is, and is exactly what the library would have written
anyway.

**Two-sentence version, for the interview:** Monte Carlo and finite differences have
overlapping but non-nested domains — MC can price a barrier under local vol but not
American exercise; FD prices American exercise but cannot touch a path functional — so any
shared base class would be enforced at runtime by "unsupported" exceptions rather than by
the type system. I therefore use free functions plus per-engine config structs, and expose
the asymmetry as data through `mc_support()` / `fd_support()`, so a caller can ask what an
engine can do instead of discovering it by catching.

**On the virtual-call cost.** Worth stating because it is the obvious follow-up and because
it is *not* the reason. An indirect call through a vtable costs roughly 1–3 ns when the
branch predictor gets the target right, and the MC inner loop already spends ~15–30 ns per
step on the RNG plus the `erfc`/`exp` of the inverse-normal transform and the exponential in
the log-Euler step. So a virtual payoff call would be well under 10% — real, measurable at
10⁷ paths, and not by itself decisive. The decision is about honesty, not nanoseconds. (The
one place this library *does* accept runtime indirection is `LocalVolFn`, a `std::function`,
because in Phase 6 that callable can be a Python function crossing the pybind11 boundary.
That indirection is unavoidable, so it is measured rather than avoided — Phase 6's
deliverable is the slowdown factor.)

---

## 2. What the FD solver cannot consume (point 2)

The handbook's framing says a discretely monitored barrier "needs either a dimension per
monitoring date or a specialised treatment". **I think the first half of that is wrong and
I want to flag it rather than repeat it.** The correct statement:

**It IS priceable on a one-dimensional grid, and no extra dimension is needed.** The
knock-out predicate `F ≥ B` depends only on the *current* forward. "Have I been above B" is
never *remembered* — it is *enforced*, by overwriting the region `x ≥ log(B/K)` on the whole
time layer at each monitoring date and continuing. A dimension per monitoring date would be
needed only if the payoff had to carry history forward.

The "specialised treatment" is real, though, and it costs three things, all enforced by the
engine and all reported (NUMERICS N018):

1. **The time grid is no longer yours.** Every monitoring date must be a time node, so the
   timeline is the union of the uniform grid and the schedule and Δτ is non-uniform. The
   requested timestep count becomes a lower bound. Interpolating in time to an unaligned
   date is first-order and would silently destroy the O(Δτ²) claim.
2. **The barrier should be on a node.** If it is not, the knock-out is applied at the wrong
   level by up to Δx/2 and space convergence falls from O(Δx²) to O(Δx), one-signed. The
   engine reports `barrier_on_node`; it does *not* move the grid, because moving the grid
   changes the contract you priced.
3. **Rannacher must be restarted after every monitoring date**, not only at expiry. Each
   date injects a fresh value discontinuity at the barrier. Smoothing only the terminal
   condition and then Crank–Nicolsoning through twelve monthly dates produces eleven new
   oscillations.

**What the FD solver genuinely, structurally cannot consume** — `PathDependence::PathFunctional`:
an arithmetic Asian, a lookback, a cliquet, a realised-variance payoff. These depend on a
functional of the path (a running average, a running maximum) that cannot be recovered from
the current forward. A backward PDE needs one extra state dimension per functional: a 2-D
grid, a different operator, a different linear solve, a different convergence analysis. That
is a different program, not a flag on this one, and `fd_support()` returns `Unsupported`
with that reason rather than a number. Nothing in the library is of this kind today; the
enumerator exists so the day one is added it is a loud exception at the front door and a
compile error at every `switch`, not a plausible wrong price.

The asymmetry runs both ways, which is the point: **American exercise** is `Supported` by FD
and `Unsupported` by MC. And **local volatility** is `Supported` by MC today and
`Unsupported` by FD until the variable-coefficient operator is built (the PDE is perfectly
valid with σ(t,x), but the matrix must then be rebuilt every step and the convergence study
redone — scoped work, not a free consequence).

**"What breaks when someone asks for an American barrier?"** Nothing in the payoff
description — both features are state-local predicates and compose fine. What breaks is one
*solver* choice: `AmericanMethod::BrennanSchwartz` assumes the exercise region is a single
connected interval at one end of the domain, and the continuation region of an American
up-and-out call is not an interval. `fd_support()` rejects that specific combination and
PSOR or explicit projection still work. That is the interface doing its job: the failure is
attributable to one enumerator, not to "the barrier abstraction".

---

## 3. Fifty products instead of three (point 5)

Two choices would change, and one would not.

**`PayoffKind` as a closed enum + `switch` would go.** Today it is the *right* choice
precisely because the set is small and closed: with `-Wall -Werror`, a `switch` with no
`default` makes the compiler point at every site that must be updated when an enumerator is
added, and at three products that exhaustiveness is worth more than extensibility. At fifty,
the same mechanism inverts: every new product touches every engine's dispatch, recompiles
the world, and — decisively — a client cannot add a product without editing the library. I
would move to a payoff interface with virtual `terminal_value` / `exercise_value` /
`monitoring_predicate` plus a capability descriptor (path-dependence class, terminal
regularity) that engines query instead of switching on a type tag, and eat the indirect call.

**The engine entry points would grow a registry or a dispatcher.** With fifty products and
three or four engines, "which engine can price this, and which is cheapest at the accuracy I
asked for" becomes a real decision that a caller should not re-derive. `EngineSupport` is
already the right shape for that; it would gain a cost model and move behind a
`price(contract, market, accuracy_target)` front door.

**`PriceResult` and the exception hierarchy would not change**, and that is worth saying: a
value with a standard error, a method tag and a typed diagnostics payload scales fine, and
`DiagnosticsPayload` is already a variant that takes new alternatives without touching
existing ones.

**Why this does not justify building for fifty today.** The virtual-payoff design is not
free: it costs an indirect call in both inner loops, it gives up the compiler's
exhaustiveness check (which at three products is the single most useful safety property in
the design), it makes every payoff heap-allocated and non-aggregate, and it makes the
pybind11 layer materially harder because a Python-defined payoff subclass has to cross the
boundary on every path. I would be paying all of that, now, to make a hypothetical
forty-seventh product cheaper. The concrete cost of being wrong is bounded and known: three
`switch` statements and a mechanical refactor that the compiler drives end to end, with the
existing tests as the safety net. That is a genuinely cheap migration, and it is a much
better trade than the certainty of paying today. It is also the same rule CLAUDE.md applies
to templates — no abstraction without a second instantiation in the repo — applied to
inheritance instead.

---

## 4. Smaller decisions worth recording

- **No bare `double` price anywhere.** Every pricing function returns `PriceResult`. A bare
  double cannot say how it was computed or how uncertain it is. `normal_cdf` and
  `put_call_parity_residual` return doubles because they are a probability and a residual,
  not prices.
- **`DiagnosticsPayload` is a `std::variant`, not one flat struct.** The three engines have
  disjoint diagnostic vocabularies; an FD result reporting `paths = 0` is the same category
  of lie as a fake base class. `Method` is pinned to the variant's alternative indices by
  `static_assert`, so the two cannot drift.
- **Expiry lives in `MarketInputs` only, never in `ContractSpec`.** Storing it in both makes
  it possible for them to disagree. `ContractSpec` is a pure payoff description; its only
  time-like data is the monitoring schedule, which is validated against `T` at pricing time.
- **`VolSpec` is a variant of `FlatVol | LocalVol`.** "Flat vol *and* a surface" and
  "neither" are both unrepresentable. Flat vol is first-class rather than a degenerate
  surface because it is the only case with a closed-form oracle.
- **No `errors.hpp`.** The exception hierarchy lives in `types.hpp` because every header
  needs it and `types.hpp` is already the root of the include graph.
- **`BarrierSpec` has no "continuous monitoring" option.** A continuously monitored barrier
  is a different contract with a different price. If it is wanted it arrives as its own
  enumerator plus a Broadie–Glasserman–Kou continuity correction, both visible in the type
  system.
- **`localvol.hpp` consumes a *grid*, not SVI parameters.** Handbook 01 calibrates raw SVI
  in total implied variance and differentiates it into Dupire local vol; this library
  consumes the result as numpy arrays. Reimplementing the calibration would not strengthen
  Phase 7's independent-implementations argument — it would add a second surface and
  confound any pricing disagreement with a surface disagreement. It would also mean adding a
  JSON or Parquet dependency, which CLAUDE.md's pinned dependency set does not allow.
- **`NormalRng` is a concrete class, not an interface.** One generator exists today. When
  Sobol arrives it will be the second instantiation and *then* the abstraction gets designed
  against two real implementations — and note that Sobol is not substitutable behind a
  stateful `next_normal()` anyway, since it needs the dimension index of each draw. Designing
  that interface today would very likely produce the wrong interface.

---

## 5. Known conflicts and open questions

- **`std::span` vs C++17.** CLAUDE.md asks for `std::span` views instead of
  pointer-plus-length. `std::span` is C++20 and the project is pinned to C++17, so
  `NormalRng::fill_normals` takes `std::vector<double>&`. Language-version constraint, not a
  design preference; revisit if the standard is raised.
- **The local-vol coordinate shift (NUMERICS N021) is a modelling decision, not an
  interface one, and it is the thing in this design I am least willing to have decided
  unilaterally.** The derivation is in `localvol.hpp` and is exact under deterministic rates;
  the shift `log(C(T)/C(t))` is expressible purely in forwards and discount factors, so it
  respects the Black-76 rule. But it changes prices on any asset with a dividend or repo
  spread, which includes the index Handbook 01 calibrates. `apply_carry_shift` defaults to
  `true`; Phase 7 should measure the difference at least once so the size of the effect is a
  number rather than an assumption.
