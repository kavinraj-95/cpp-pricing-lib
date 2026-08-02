#pragma once

/// \file fd.hpp
/// \brief Finite-difference engine: theta-method in log-forward space with
///        configurable Rannacher startup, a Thomas tridiagonal solve, grid
///        Greeks, and (Phase 5) American exercise as a linear complementarity
///        problem.
///
/// THE EQUATION
///   In Black-76 forward form there is no rate in the PDE at all. Let
///   \f$U(t,x)=\mathbb{E}^{T}_{t}\bigl[g(F_T)\bigr]\f$ be the UNDISCOUNTED
///   \f$T\f$-forward-measure expectation and \f$x=\log(F/K)\f$ the log-forward.
///   Since \f$dF/F=\sigma\,dW^{T}\f$, Ito gives
///   \f$dx=-\tfrac12\sigma^2dt+\sigma\,dW^{T}\f$ and the Kolmogorov backward
///   equation is
///   \f[
///     \frac{\partial U}{\partial t}
///     \;+\; \tfrac12\,\sigma^2(t,x)\left(
///        \frac{\partial^2 U}{\partial x^2} - \frac{\partial U}{\partial x}
///     \right) \;=\; 0,
///     \qquad U(T,x)=g\!\left(Ke^{x}\right).
///   \f]
///   NUMERICS N010.
///   The price is \f$V = D(0,T)\,U(0,x_0)\f$ with \f$x_0=\log(F(0,T)/K)\f$: the
///   discount factor multiplies once, at the end. This is a real advantage of the
///   forward form -- no \f$rV\f$ source term, no \f$(r-q)\f$ drift, so for constant
///   \f$\sigma\f$ the operator has CONSTANT coefficients and the matrix is built
///   once and reused for every time step.
///
/// TIME DISCRETISATION (theta method)
///   In \f$\tau = T-t\f$, with \f$\mathcal{L}=\tfrac12\sigma^2(\partial_{xx}
///   -\partial_x)\f$ and central second-order differences in space,
///   \f[
///     \bigl(I-\theta\,\Delta\tau\,\mathcal{L}_h\bigr)U^{n+1}
///     \;=\;\bigl(I+(1-\theta)\,\Delta\tau\,\mathcal{L}_h\bigr)U^{n}.
///   \f]
///   NUMERICS N014. Three cases:
///     - \f$\theta=0\f$ explicit: \f$O(\Delta\tau)+O(\Delta x^2)\f$, CONDITIONALLY
///       stable, requiring \f$\sigma^2\Delta\tau/\Delta x^2 \le 1\f$.
///     - \f$\theta=1\f$ fully implicit: \f$O(\Delta\tau)+O(\Delta x^2)\f$,
///       unconditionally stable AND L-stable (high-frequency modes are annihilated).
///     - \f$\theta=\tfrac12\f$ Crank-Nicolson: \f$O(\Delta\tau^2)+O(\Delta x^2)\f$,
///       unconditionally stable in the von Neumann sense but NOT unconditionally
///       monotone and NOT L-stable. The amplification factor for the mode of
///       wavenumber \f$\kappa\f$ is
///       \f$g=\bigl(1-(1-\theta)\lambda\bigr)/\bigl(1+\theta\lambda\bigr)\f$ with
///       \f$\lambda = 2\sigma^2\Delta\tau\sin^2(\kappa\Delta x/2)/\Delta x^2 \ge 0\f$;
///       at \f$\theta=\tfrac12\f$, \f$g\to-1\f$ as \f$\lambda\to\infty\f$, so the
///       highest-frequency content of a kinked or jumped terminal condition is not
///       damped at all -- it merely flips sign each step. That is the oscillation,
///       and it shows up in gamma first because differencing twice amplifies the
///       shortest wavelength by \f$O(\Delta x^{-2})\f$.
///
/// RANNACHER STARTUP
///   NUMERICS N015. Replace the first Crank-Nicolson steps with fully implicit HALF
///   steps. Four half steps (i.e. the first two full steps' worth) damp the
///   high-frequency modes by \f$|g|\le(1+\lambda/2)^{-4}\to0\f$ before
///   Crank-Nicolson ever runs, and second-order global convergence in time is
///   retained. Rannacher (1984); Giles and Carter, "Convergence analysis of
///   Crank-Nicolson and Rannacher time-marching", Journal of Computational Finance
///   9(4) (2006), 89-112, which proves the \f$O(\Delta\tau^2)\f$ retention and is
///   the source for "two implicit steps, four half steps".
///
/// LINEAR ALGEBRA
///   NUMERICS N016. The system is tridiagonal and is solved by the Thomas
///   algorithm in \f$O(n)\f$: one forward elimination sweep and one back
///   substitution, ~5n multiply-adds and n divisions, no fill-in, \f$O(n)\f$
///   storage. Thomas is stable without pivoting when the matrix is diagonally
///   dominant. For this operator, with \f$a=\tfrac12\sigma^2\f$ (diffusion) and
///   \f$\mu=-\tfrac12\sigma^2\f$ (drift), the cell Peclet condition that makes both
///   off-diagonals negative and the matrix an M-matrix is
///   \f$|\mu|\Delta x/(2a) \le 1\f$, i.e. \f$\Delta x \le 2\f$ in LOG units. A
///   6-standard-deviation grid at \f$\sigma\sqrt{T}=0.2\f$ with 200 nodes has
///   \f$\Delta x\approx 0.012\f$, so the condition holds by more than two orders of
///   magnitude and there is no need for upwinding and no need for pivoting. It is
///   checked anyway, and violating it raises SchemeConfigurationError.
///
/// GREEKS FROM THE GRID
///   NUMERICS N022. With \f$x=\log(F/K)\f$,
///   \f[
///     \Delta = \frac{D}{F}\,\frac{\partial U}{\partial x},
///     \qquad
///     \Gamma = \frac{D}{F^2}\left(
///        \frac{\partial^2 U}{\partial x^2} - \frac{\partial U}{\partial x}\right),
///     \qquad
///     \Theta = -\,D\,\frac{\partial U}{\partial \tau}.
///   \f]
///   Read with central differences at the node nearest \f$x_0\f$, these are
///   \f$O(\Delta x^2)\f$ accurate in the smooth interior and UNRELIABLE (a) within
///   one or two cells of the strike, where the terminal kink's smoothing error is
///   concentrated, (b) within one cell of either grid boundary, where the stencil
///   becomes one-sided and inherits the boundary condition's error, and (c) at
///   every node above a barrier, where the solution is identically the rebate and
///   its derivatives are meaningless. Vega and rho are NOT available from a single
///   solve and are reported as kUndefined.
///
/// UNITS: see types.hpp.

#include <cstdint>
#include <vector>

#include "pricecore/payoff.hpp"
#include "pricecore/types.hpp"

namespace pricecore {

// ---------------------------------------------------------------------------
// Tridiagonal solver (its own tested unit)
// ---------------------------------------------------------------------------

/// A tridiagonal system \f$Mu=b\f$ of dimension n.
///
/// Stored as three vectors rather than a banded matrix class because that is what
/// the Thomas algorithm actually consumes and because it makes the independent
/// test against a dense LU trivial to write.
struct TridiagonalSystem {
  /// Sub-diagonal, size n. lower[0] is unused and must be 0.0.
  std::vector<double> lower;
  /// Main diagonal, size n.
  std::vector<double> diag;
  /// Super-diagonal, size n. upper[n-1] is unused and must be 0.0.
  std::vector<double> upper;
};

/// Solve \f$Mu=b\f$ by the Thomas algorithm (Thomas 1949; see also Press et al.,
/// "Numerical Recipes", 3rd ed., section 2.4).
///
/// Does NOT pivot. The caller is responsible for the matrix being diagonally
/// dominant; see NUMERICS N016 for why this one always is. A zero or vanishing
/// pivot raises SchemeConfigurationError naming the row and the pivot value rather
/// than producing an infinity.
///
/// Complexity \f$O(n)\f$ time, \f$O(n)\f$ scratch. \c out is resized to n.
///
/// This is tested against a dense LU solve on random diagonally dominant systems
/// to 1e-12 BEFORE it is used by anything, because a tridiagonal solver that is
/// subtly wrong produces plausible option prices.
void thomas_solve(const TridiagonalSystem &system, const std::vector<double> &rhs,
                  std::vector<double> &out);

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

/// Where the strike sits relative to the space grid. NUMERICS N012.
enum class StrikePlacement {
  /// Put the strike exactly on a node. Correct choice for a KINKED payoff: the
  /// terminal condition is then represented exactly at the kink and the
  /// \f$O(\Delta x^2)\f$ space order survives. Default.
  OnNode,

  /// Put the strike exactly midway between two nodes. Correct choice for a
  /// DISCONTINUOUS payoff (the cash-or-nothing digitals): sampling a jump at a
  /// node makes the represented terminal condition depend on which side the
  /// comparison falls, which is a first-order error that does not shrink smoothly
  /// under refinement, whereas straddling the jump averages it out.
  MidCell
};

/// Treatment of the two grid boundaries. NUMERICS N013.
enum class BoundaryCondition {
  /// Dirichlet with the asymptotic value of the contract. For a call this is
  /// \f$U\to0\f$ as \f$x\to-\infty\f$ and \f$U\to K(e^{x}-1)\f$ as
  /// \f$x\to+\infty\f$; the latter is EXACT under the martingale property of the
  /// forward, not merely asymptotic, which is a genuine advantage of forward form.
  /// Its weakness is that it must be derived per payoff, and for a payoff whose
  /// asymptotics you get wrong it is confidently wrong.
  DirichletAsymptotic,

  /// Linearity: impose \f$\partial^2 U/\partial x^2 = 0\f$ at both ends. Payoff
  /// agnostic and therefore robust -- it is right for anything asymptotically
  /// affine in \f$e^{x}\f$ -- at the cost of being only approximately right for the
  /// vanilla where the exact value is known. Default, because the engine must also
  /// serve the digitals, the barrier and (Phase 5) the American put, and one
  /// boundary treatment that is uniformly good beats four that are individually
  /// optimal and separately maintained.
  LinearityZeroGamma
};

/// How the American early-exercise constraint is imposed. NUMERICS N017.
enum class AmericanMethod {
  /// Take \f$U \leftarrow \max(U,\psi)\f$ after each completed time step. Simple
  /// and widely used, but it solves the unconstrained system and then projects,
  /// which is NOT the linear complementarity problem: the constraint is enforced
  /// only at time-step granularity, so the error is \f$O(\Delta\tau)\f$ and it is
  /// concentrated in a band around the free boundary, destroying the second-order
  /// time accuracy exactly where the answer is interesting.
  ExplicitProjection,

  /// Projected successive over-relaxation: apply the constraint INSIDE the
  /// iterative linear solve, so the converged iterate satisfies the discrete LCP.
  /// Solves the right problem. Costs an unpredictable number of iterations per
  /// step and gives up the direct tridiagonal solve.
  Psor,

  /// Brennan-Schwartz: a modified back substitution that imposes the constraint
  /// during the Thomas sweep, giving the exact LCP solution at Thomas cost in ONE
  /// pass. Relies on the exercise region being a single connected interval at one
  /// end of the domain, which holds for a vanilla American put and fails for, e.g.
  /// a payoff with two exercise regions or an American up-and-out call, where the
  /// continuation region is not an interval.
  BrennanSchwartz
};

/// Default grid half-width in standard deviations of the log-forward. NUMERICS N011.
///
/// The domain is \f$x_0 \pm n\,\sigma\sqrt{T}\f$. Chosen at 6: the probability mass
/// outside is \f$\approx 2\times10^{-9}\f$, and because the boundary condition is
/// itself accurate (exact, for a call under DirichletAsymptotic) the truncation
/// error is far smaller than that bound suggests. Provisional -- Phase 4 re-derives
/// it by measuring truncation error against the closed form and this row is updated
/// with the measurement.
inline constexpr double kDefaultGridHalfWidthStdDev = 6.0;

/// Default Rannacher budget: four fully implicit half steps. NUMERICS N015.
inline constexpr std::uint64_t kDefaultRannacherHalfSteps = 4;

/// Default PSOR over-relaxation parameter. NUMERICS N017.
///
/// 1.5 sits in the usual 1.2-1.8 band. The optimal \f$\omega\f$ for SOR on a
/// tridiagonal system is \f$2/(1+\sqrt{1-\rho(J)^2})\f$ with \f$\rho(J)\f$ the
/// Jacobi spectral radius, which for this operator depends on \f$\sigma^2
/// \Delta\tau/\Delta x^2\f$ and therefore on the grid; 1.5 is a robust default
/// rather than a computed optimum, and PSOR's iteration count is reported in the
/// diagnostics so a bad choice is visible rather than merely slow.
inline constexpr double kDefaultPsorOmega = 1.5;

/// Default PSOR convergence tolerance: max-norm change between successive
/// iterates, in currency units of the UNDISCOUNTED value. NUMERICS N017.
///
/// 1e-10 is roughly six orders of magnitude tighter than the \f$O(\Delta x^2)\f$
/// discretisation error at any grid this library will run, so the iteration is
/// never the accuracy bottleneck and the measured convergence order is the
/// scheme's, not the solver's.
inline constexpr double kDefaultPsorTolerance = 1.0e-10;

/// Default PSOR iteration cap. Exceeding it throws ConvergenceError with the
/// achieved residual; it never returns the unconverged iterate.
inline constexpr std::uint64_t kDefaultPsorMaxIterations = 10000;

/// Finite-difference engine configuration. Every knob that changes a number is
/// here. In particular \c theta and \c rannacher_half_steps are configuration and
/// not hardcoded, because Phase 4's deliverable is a plot of grid gamma WITH and
/// WITHOUT Rannacher on the same axes and that plot cannot be produced from a
/// library that has made the choice for you.
struct FdConfig {
  /// Space nodes including both boundary nodes. Must be >= 3.
  std::uint64_t space_nodes = 401;

  /// Time steps requested over \f$[0,T]\f$. The realised count can be larger when
  /// monitoring dates must be inserted; FdDiagnostics::timesteps reports the truth.
  std::uint64_t timesteps = 200;

  /// Theta of the theta method. Must lie in [0,1]. 0.5 is Crank-Nicolson.
  double theta = 0.5;

  /// Number of fully implicit HALF steps to run before switching to the theta
  /// scheme, at expiry and again after each monitoring date. 0 disables Rannacher
  /// entirely, which is required in order to demonstrate the oscillation.
  std::uint64_t rannacher_half_steps = kDefaultRannacherHalfSteps;

  /// Grid half-width in standard deviations of the log-forward.
  double grid_half_width_std_dev = kDefaultGridHalfWidthStdDev;

  StrikePlacement strike_placement = StrikePlacement::OnNode;

  BoundaryCondition boundary = BoundaryCondition::LinearityZeroGamma;

  /// Only consulted when ContractSpec::exercise == ExerciseStyle::American.
  AmericanMethod american_method = AmericanMethod::BrennanSchwartz;
  double psor_omega = kDefaultPsorOmega;
  double psor_tolerance = kDefaultPsorTolerance;
  std::uint64_t psor_max_iterations = kDefaultPsorMaxIterations;

  /// Extract the early exercise boundary into FdDiagnostics. Costs one scan of
  /// each time layer, so it is opt-in.
  bool extract_free_boundary = false;

  /// Compute delta, gamma and theta from the grid and populate
  /// PriceResult::greeks. Nearly free (one extra time layer retained), so it
  /// defaults on.
  bool compute_greeks = true;
};

// ---------------------------------------------------------------------------
// What this engine can and cannot consume  (requirement 2)
// ---------------------------------------------------------------------------

/// Whether the FD engine can price this contract, and if not, why.
///
/// THIS FUNCTION IS THE INTERFACE'S HONESTY MECHANISM. It exists so that the
/// asymmetry between the two engines is a value a caller can inspect, not a
/// footnote in a design document. The verdicts:
///
///   PathDependence::None (European call/put, both digitals), European exercise
///       -> Supported. One space dimension, one terminal condition.
///
///   PathDependence::None, AMERICAN exercise
///       -> Supported. The obstacle problem is state-local; see AmericanMethod.
///          Note this is a contract the MONTE CARLO engine cannot price without a
///          different algorithm. The asymmetry runs both ways.
///
///   PathDependence::DiscreteStateMonitored (the up-and-out call), European
///       -> SupportedWithConstraints. This deserves a precise statement, because
///          it is the case the handbook flags and it is easy to be sloppy about
///          in both directions.
///
///          It IS priceable on a one-dimensional grid. The knock-out predicate
///          depends only on the CURRENT forward, so at each monitoring date the
///          solver overwrites the whole region \f$x \ge \log(B/K)\f$ with the
///          discounted rebate and continues. No extra dimension is needed. What
///          would need a dimension per monitoring date is a payoff that had to
///          remember something about the path; "have I been above B" is not
///          remembered, it is enforced by killing the domain.
///
///          The constraints, all enforced by the engine, all costing something:
///            (1) every monitoring date must be a node of the time grid. The
///                timeline is therefore built from the union of the uniform grid
///                and the schedule, so \f$\Delta\tau\f$ is NOT uniform and the
///                requested timestep count is a lower bound. An unaligned
///                monitoring date would require interpolating in time, which is
///                first-order and would silently destroy the second-order claim.
///            (2) the barrier should land on a node. If it does not, the knock-out
///                is applied at the wrong level by up to \f$\Delta x/2\f$ and space
///                convergence degrades from \f$O(\Delta x^2)\f$ to
///                \f$O(\Delta x)\f$. The engine reports
///                FdDiagnostics::barrier_on_node rather than silently moving the
///                grid; moving the grid changes the contract you priced.
///            (3) each monitoring date injects a NEW value discontinuity at the
///                barrier, so Rannacher smoothing must be restarted after every
///                one of them, not only at expiry. A solver that Rannacher-smooths
///                only the terminal condition and then Crank-Nicolsons through
///                twelve monthly barrier dates produces eleven fresh oscillations.
///          NUMERICS N018.
///
///   PathDependence::DiscreteStateMonitored, AMERICAN exercise
///       -> SupportedWithConstraints for the grid, but AmericanMethod::
///          BrennanSchwartz is Unsupported for it: the continuation region of an
///          American up-and-out call is not a single connected interval, so the
///          one-pass sweep's assumption fails. PSOR or explicit projection only.
///
///   PathDependence::PathFunctional
///       -> Unsupported, structurally and permanently for this solver. An
///          arithmetic Asian, a lookback, a cliquet or a realised-variance payoff
///          depends on a functional of the path that CANNOT be recovered from the
///          current forward. A backward PDE would need one extra state dimension
///          per such functional (the running average, the running maximum), i.e. a
///          two-dimensional grid, a different operator, a different solver and a
///          different convergence analysis. That is a different program, not a
///          flag on this one, and this engine says so instead of returning a
///          number. No payoff in this library is of this kind today; the verdict
///          exists so that the day one is added, the failure is a loud exception
///          at the front door rather than a plausible wrong price.
///
///   Local volatility (MarketInputs::vol holding LocalVol)
///       -> Unsupported until the variable-coefficient operator is built. The PDE
///          above is perfectly valid with \f$\sigma(t,x)\f$, but the matrix then
///          has to be rebuilt every step and the convergence study has to be
///          redone, so it is scoped work rather than a free consequence. Monte
///          Carlo takes local vol today; FD does not. Again, the asymmetry is
///          real, and again it is reported rather than hidden.
EngineSupport fd_support(const ContractSpec &contract, const MarketInputs &market,
                         const FdConfig &config);

// ---------------------------------------------------------------------------
// Entry point
// ---------------------------------------------------------------------------

/// Price a contract by finite differences.
///
/// Returns a PriceResult with \c method == Method::FiniteDifference,
/// \c standard_error == kUndefined (a deterministic scheme has a discretisation
/// error, which is NOT a standard error -- see types.hpp), \c greeks populated with
/// delta, gamma and theta when FdConfig::compute_greeks is set (vega and rho stay
/// kUndefined), and an FdDiagnostics payload carrying the realised grid dimensions
/// and steps, the Rannacher half-step count, PSOR iteration counts, whether the
/// strike and barrier landed on nodes, the realised grid extent and steps, the
/// boundary-event count, and the free boundary when requested.
///
/// EXPECTED ORDER OF CONVERGENCE
///   \f$O(\Delta x^2) + O(\Delta\tau^2)\f$ for a European vanilla with
///   \f$\theta=1/2\f$, Rannacher startup enabled and the strike on a node. Refining
///   space and time together in a fixed ratio and fitting the observed order
///   against the closed form should give 2 in both; that measurement, not this
///   sentence, is Phase 4's deliverable. Without Rannacher the order in time
///   degrades and gamma oscillates; with \f$\theta=1\f$ the order in time is 1;
///   with a discontinuous terminal condition or a barrier off-node the order in
///   space degrades to 1.
///
/// \throws InvalidInputError on a bad market or contract.
/// \throws SchemeConfigurationError on an inconsistent configuration: theta outside
///         [0,1], fewer than 3 space nodes, zero time steps, more Rannacher half
///         steps than 2x the time steps, an explicit run (\f$\theta<1/2\f$) whose
///         \f$\sigma^2\Delta\tau/\Delta x^2\f$ exceeds its stability limit, a
///         non-positive grid half-width, a PSOR tolerance that is not positive,
///         or a violation of the Peclet condition of NUMERICS N016. The explicit
///         stability check is a HARD failure, not a warning: an unstable run
///         returns garbage that looks like a price.
/// \throws ConvergenceError if PSOR exceeds psor_max_iterations at any step.
/// \throws UnsupportedContractError when fd_support() says Unsupported.
PriceResult fd_price(const ContractSpec &contract, const MarketInputs &market,
                     const FdConfig &config);

} // namespace pricecore
