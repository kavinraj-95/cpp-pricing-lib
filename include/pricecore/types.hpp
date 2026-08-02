#pragma once

/// \file types.hpp
/// \brief Core value types: MarketInputs, ContractSpec, PriceResult, Greeks,
///        the diagnostics payloads, and the exception hierarchy.
///
/// UNITS AND CONVENTIONS (binding for the whole library; see docs/NUMERICS.md N001)
///   - All times are in YEARS as \c double, ACT/365F. This matches the Handbook 01
///     reference implementation (its docs/ASSUMPTIONS.md rows A001 and A008), so a
///     tenor cannot be measured one way in Python and another way here.
///   - All pricing is in BLACK-76 FORWARD FORM. The state variable is the forward
///     \f$F(t,T)\f$ to the option expiry. Spot and dividend yield do not appear
///     anywhere in this library, by construction, not by convention.
///   - Discounting enters only through a single scalar discount factor
///     \f$D(0,T)\f$ for the option expiry. There is no yield curve object and no
///     compounding convention to get wrong: \f$D\f$ is the number, not the rate.
///   - Volatilities are ANNUALISED lognormal (Black) volatilities as decimals
///     (0.20 means 20%), never percentages, never variances.
///   - Money amounts (forward, strike, barrier, cash, rebate, prices) are all in
///     the same, unspecified, currency unit. The library never converts.
///
/// DESIGN NOTE
///   There is no separate errors.hpp. The exception hierarchy lives here because
///   every other header needs it and types.hpp is already the root of the include
///   graph. See docs/design_interfaces.md.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

namespace pricecore {

// ---------------------------------------------------------------------------
// Numeric conventions
// ---------------------------------------------------------------------------

/// The library's canonical "this quantity is not defined here" value.
///
/// NUMERICS N002. We use a quiet NaN rather than 0.0 for a missing standard error
/// or a missing Greek, because 0.0 is a legitimate value that a caller would
/// silently believe. NaN propagates and compares false, so a caller who forgets to
/// check gets an obviously wrong answer instead of a plausibly wrong one.
inline constexpr double kUndefined = std::numeric_limits<double>::quiet_NaN();

/// Absolute tolerance used only for *structural* input validation: asserting that
/// a monitoring schedule is strictly increasing and terminates at or before the
/// option expiry. NUMERICS N023.
///
/// Chosen as ~1e4 * DBL_EPSILON on a time scale of O(1) year, so that a schedule
/// assembled in Python from ACT/365F day counts (a division by 365.0, hence a few
/// ulp of representation error) round-trips into C++ without tripping the check,
/// while any genuine mis-specification -- a duplicated date, an out-of-order date,
/// a monitoring date past expiry -- is orders of magnitude larger and is rejected.
/// It is NOT a numerical tolerance for any pricing quantity.
inline constexpr double kScheduleTolerance = 1.0e-12;

/// Upper admissible bound on the discount factor. NUMERICS N023.
///
/// Chosen as 1.10, i.e. roughly a -9.5% continuously compounded rate at T = 1y.
/// The Handbook 01 parity fit on the 2026-07-31 SPY snapshot produced discount
/// factors above 1 on the front expiries (implied rates as negative as -16%), so a
/// bound of exactly 1.0 would reject observed market data. A bound of 1.10 still
/// catches the realistic error, which is a caller passing a RATE where a FACTOR
/// was expected.
inline constexpr double kMaxDiscountFactor = 1.10;

// ---------------------------------------------------------------------------
// Exception hierarchy (requirement 4)
// ---------------------------------------------------------------------------

/// Base of every exception this library throws. Catch this to catch everything
/// pricecore can raise; catch a leaf to distinguish "you gave me nonsense" from
/// "my iteration did not converge" from "your grid is misconfigured".
///
/// Invariant: the \c what() string of every derived exception names the offending
/// quantity AND prints its value. CLAUDE.md forbids silent clamping; a message
/// that says "invalid volatility" without the number is only marginally better
/// than clamping, because it does not let the caller find the bad input.
class PricecoreError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
  ~PricecoreError() override;
};

/// A caller-supplied input is outside its admissible domain: a negative
/// volatility, a non-positive forward or strike, a non-positive time to expiry, a
/// discount factor outside (0, kMaxDiscountFactor], a barrier already breached at
/// inception, a non-monotone monitoring schedule.
///
/// This is the exception that maps to Python \c ValueError in Phase 6.
class InvalidInputError : public PricecoreError {
public:
  /// \param what_field  Name of the offending field, e.g. "MarketInputs::forward".
  /// \param value       The offending value, printed with round-trip precision.
  /// \param requirement Statement of the violated requirement, e.g. "must be > 0".
  InvalidInputError(const std::string &what_field, double value, const std::string &requirement);

  /// Overload for structural failures whose offending quantity is not one scalar,
  /// e.g. "monitoring_times[7] = 0.5 <= monitoring_times[6] = 0.5".
  explicit InvalidInputError(const std::string &message);

  ~InvalidInputError() override;
};

/// An iterative numerical routine failed to reach its stated tolerance within its
/// stated iteration budget: PSOR on the American linear complementarity problem
/// (Phase 5), or any future root find.
///
/// Carries the achieved residual and the iteration count so the caller can decide
/// to loosen the tolerance deliberately -- which is a caller's decision, never the
/// library's.
class ConvergenceError : public PricecoreError {
public:
  /// \param routine             Name of the routine, e.g. "psor".
  /// \param iterations_used     Iterations actually performed.
  /// \param achieved_residual   Residual at the last iterate.
  /// \param requested_tolerance Tolerance that was requested and not met.
  ConvergenceError(const std::string &routine, std::uint64_t iterations_used,
                   double achieved_residual, double requested_tolerance);
  ~ConvergenceError() override;
};

/// A discretisation or scheme parameter is internally inconsistent, or the
/// requested scheme cannot be run on the requested grid: theta outside [0,1], an
/// explicit scheme whose time step violates its own stability limit, fewer space
/// nodes than the stencil requires, more Rannacher half-steps than there are time
/// steps, a monitoring schedule that cannot be aligned to the timeline.
///
/// Distinct from InvalidInputError because the market and the contract are fine --
/// it is the *numerics* that were asked to do something impossible.
class SchemeConfigurationError : public PricecoreError {
public:
  SchemeConfigurationError(const std::string &what_field, double value,
                           const std::string &requirement);
  explicit SchemeConfigurationError(const std::string &message);
  ~SchemeConfigurationError() override;
};

/// The engine cannot price this ContractSpec at all, and no amount of grid
/// refinement or path count will change that.
///
/// This exception is the load-bearing consequence of the design decision recorded
/// in docs/design_interfaces.md: the two engines have genuinely different domains
/// and this library refuses to hide that behind a common base class. Callers are
/// expected to query pricecore::fd_support() / pricecore::mc_support() BEFORE
/// pricing rather than to catch this; the throw is the backstop, not the API.
class UnsupportedContractError : public PricecoreError {
public:
  /// \param engine  "monte_carlo" or "finite_difference".
  /// \param reason  Why, specifically, in terms of the payoff's structure.
  UnsupportedContractError(const std::string &engine, const std::string &reason);
  ~UnsupportedContractError() override;
};

// ---------------------------------------------------------------------------
// Volatility input
// ---------------------------------------------------------------------------

/// A time- and state-dependent local volatility, as consumed by the engines.
///
/// SIGNATURE CONTRACT (NUMERICS N021 -- read this before implementing anything):
///   \c sigma(t, x) where
///     - \c t is calendar time in years from valuation, \f$t\in[0,T]\f$;
///     - \c x is the DIMENSIONLESS log-moneyness of the simulated forward relative
///       to its own initial value, \f$x=\log\bigl(F(t,T)/F(0,T)\bigr)\f$;
///     - the return value is an annualised lognormal local volatility, a decimal.
///
/// The engine never knows what the surface's own coordinate system is. Converting
/// \c x into the calibration coordinate \f$k=\log(K/F)\f$ used by Handbook 01 is
/// the surface object's job (see localvol.hpp), so the conversion is auditable in
/// one place instead of being re-derived by every caller.
///
/// This is a std::function on purpose: in Phase 6 the callable can be a Python
/// function crossing the pybind11 boundary on every step. That indirection is
/// unavoidable, and it is the one place in this library where runtime dispatch is
/// real rather than decorative.
using LocalVolFn = std::function<double(double t, double x)>;

/// Constant (Black) volatility. The flat-vol case is first class, not a degenerate
/// local-vol surface, because it is the only case with a closed-form oracle and
/// therefore the only case that can be verified exactly.
struct FlatVol {
  /// Annualised lognormal volatility, decimal, \f$\sigma \ge 0\f$.
  /// \f$\sigma = 0\f$ is admissible and means a deterministic forward.
  double sigma = kUndefined;
};

/// Local volatility supplied as a callable. See LocalVolFn for the coordinate
/// contract. An empty std::function is an InvalidInputError, not a crash.
struct LocalVol {
  LocalVolFn sigma_loc;
};

/// The volatility specification. A variant rather than a nullable pair, so that
/// "flat vol AND a surface" and "neither" are both unrepresentable.
using VolSpec = std::variant<FlatVol, LocalVol>;

// ---------------------------------------------------------------------------
// MarketInputs (requirement 1)
// ---------------------------------------------------------------------------

/// The market state, in Black-76 forward form.
///
/// \f[
///   \text{state} \;=\; \bigl(F(0,T),\; D(0,T),\; T,\; \sigma(\cdot)\bigr)
/// \f]
///
/// There is deliberately no spot, no dividend yield, no repo rate and no interest
/// rate. Each of those is already folded into \f$F\f$ and \f$D\f$ by the
/// forward/parity extraction upstream (Handbook 01, market/forward.py). Admitting
/// them here would let a caller supply an \f$(S,q,r)\f$ triple inconsistent with
/// the \f$F\f$ they also supplied, and nothing downstream could detect it.
///
/// Reference: F. Black, "The pricing of commodity contracts", Journal of Financial
/// Economics 3 (1976), 167-179.
struct MarketInputs {
  /// Forward price to the option expiry, \f$F(0,T) > 0\f$, currency units.
  double forward = kUndefined;

  /// Discount factor to the option expiry,
  /// \f$D(0,T)\in(0,\;\text{kMaxDiscountFactor}]\f$.
  /// This is a factor, not a rate. \f$D>1\f$ (negative rates) is admissible up to
  /// kMaxDiscountFactor because real snapshots contain it.
  double discount_factor = kUndefined;

  /// Time to expiry in years, ACT/365F, \f$T > 0\f$. NUMERICS N001.
  /// \f$T = 0\f$ is rejected rather than special-cased: a caller asking for the
  /// price of an expired option wants the payoff, and should say so.
  double time_to_expiry = kUndefined;

  /// Flat volatility or a local volatility callable.
  VolSpec vol = FlatVol{};
};

/// Validate a MarketInputs. Throws InvalidInputError naming the first offending
/// field and printing its value. Never clamps, never repairs, never returns a
/// status code.
void validate(const MarketInputs &market);

// ---------------------------------------------------------------------------
// ContractSpec (requirements 1 and 2)
// ---------------------------------------------------------------------------

/// The closed set of payoffs this library prices. Three products; calls and puts
/// are separate enumerators rather than a call/put flag because the up-and-out
/// variant exists only for the call.
///
/// This is a closed enum, not an open class hierarchy, and that is the point:
/// every engine dispatches on it in a \c switch with no \c default, so adding an
/// enumerator makes -Wswitch (which is in -Wall, and -Werror is on) fail at every
/// site that must be updated. With three products, compiler-enforced
/// exhaustiveness is worth more than client extensibility. See requirement 5 in
/// docs/design_interfaces.md for what changes at fifty products.
enum class PayoffKind {
  /// \f$(F_T-K)^+\f$
  EuropeanCall,
  /// \f$(K-F_T)^+\f$
  EuropeanPut,
  /// Cash-or-nothing: \f$Q\,\mathbf{1}\{F_T > K\}\f$
  CashOrNothingCall,
  /// Cash-or-nothing: \f$Q\,\mathbf{1}\{F_T < K\}\f$
  CashOrNothingPut,
  /// Discretely monitored up-and-out call,
  /// \f[
  ///   (F_T-K)^+\,\mathbf{1}\Bigl\{\max_{t_i\in\mathcal{M}} F_{t_i} < B\Bigr\}
  ///   \;+\; R\,\mathbf{1}\bigl\{\exists\,t_i\in\mathcal{M}: F_{t_i}\ge B\bigr\}
  /// \f]
  /// with \f$\mathcal{M}\f$ the monitoring schedule, \f$B\f$ the barrier and
  /// \f$R\f$ the rebate, both from BarrierSpec.
  UpAndOutCall
};

/// Exercise style. American is declared in Phase 1 so that the engine
/// configuration and diagnostics types do not have to change shape in Phase 5; it
/// is rejected by every engine until Phase 5 lands.
enum class ExerciseStyle {
  European,
  /// Exercisable at any time in \f$[0,T]\f$; in the discretised solver, at any
  /// time node. Priced as a linear complementarity problem, see fd.hpp.
  American
};

/// A knock-out barrier with an explicit, discrete monitoring schedule.
///
/// There is deliberately no "continuous monitoring" option. A continuously
/// monitored barrier is a different contract with a different price, and
/// pretending a very fine discrete schedule is the same thing is exactly the kind
/// of quiet lie this library is trying not to tell. If continuous monitoring is
/// ever wanted it arrives as its own enumerator plus a Broadie-Glasserman-Kou
/// continuity correction, both visible in the type system.
struct BarrierSpec {
  /// Barrier level \f$B\f$, same currency units as forward and strike.
  /// For UpAndOutCall: \f$B > K\f$ and \f$B > F(0,T)\f$. A barrier already
  /// breached at inception is an InvalidInputError, not a zero price.
  double level = kUndefined;

  /// Rebate \f$R \ge 0\f$ paid AT EXPIRY (not at the knock-out date) if the
  /// barrier is breached. Defaults to zero. Paying at expiry rather than at the
  /// hit is a modelling choice; it is stated here because the two differ by a
  /// discount factor and the difference is otherwise silent.
  double rebate = 0.0;

  /// Monitoring dates \f$\mathcal{M}=\{t_1<\dots<t_m\}\f$ in years from
  /// valuation, strictly increasing, all in \f$(0,T]\f$, non-empty. Whether
  /// \f$T\f$ itself is a monitoring date is the caller's decision and is never
  /// inferred or appended.
  std::vector<double> monitoring_times;
};

/// The contract. A pure payoff description: it carries no market state and no time
/// to expiry. Expiry lives in MarketInputs::time_to_expiry and only there, so the
/// two can never disagree.
struct ContractSpec {
  PayoffKind payoff = PayoffKind::EuropeanCall;

  /// Strike \f$K > 0\f$, currency units.
  double strike = kUndefined;

  /// Cash amount \f$Q\f$ for the cash-or-nothing payoffs. Must be kUndefined for
  /// every other PayoffKind: a populated field on a payoff that ignores it is a
  /// mis-specified contract and is rejected, not silently dropped.
  double cash_amount = kUndefined;

  ExerciseStyle exercise = ExerciseStyle::European;

  /// Present if and only if payoff == PayoffKind::UpAndOutCall.
  std::optional<BarrierSpec> barrier;
};

/// Validate a ContractSpec against the market it will be priced in. Cross-checks
/// that cannot be made on either object alone live here: barrier not already
/// breached at \f$F(0,T)\f$, monitoring times inside \f$(0,T]\f$, cash_amount
/// present exactly for the digitals, barrier present exactly for UpAndOutCall.
/// Throws InvalidInputError.
void validate(const ContractSpec &contract, const MarketInputs &market);

// ---------------------------------------------------------------------------
// Results (requirement 1)
// ---------------------------------------------------------------------------

/// Which engine produced a PriceResult.
///
/// The underlying values are pinned to the alternative indices of
/// DiagnosticsPayload; the static_asserts below enforce that, so the enumerator
/// and the variant can never drift apart.
enum class Method : std::size_t { Analytic = 0, MonteCarlo = 1, FiniteDifference = 2 };

/// Sensitivities, all in Black-76 forward form. Any Greek an engine does not
/// produce is kUndefined (NaN), never 0.0. NUMERICS N002, N022.
///
/// - \f$\Delta = \partial V/\partial F\f$: FORWARD delta. There is no spot in this
///   library, so there is no spot delta, and the two differ by \f$1/D(0,T)\f$.
/// - \f$\Gamma = \partial^2 V/\partial F^2\f$, likewise with respect to the forward.
/// - \f$\mathcal{V} = \partial V/\partial\sigma\f$ per UNIT of volatility, so the
///   familiar "per vol point" number is 0.01 times this. The library does not
///   scale it for you.
/// - \f$\Theta = \partial V/\partial t = -\,\partial V/\partial T\f$ per YEAR. The
///   library does not divide by 365 or 252.
/// - \f$\rho = \partial V/\partial r\f$ with \f$D(0,T)=e^{-rT}\f$, holding the
///   forward fixed. In pure forward form this is exactly \f$-T\,V\f$; it is
///   reported anyway, because a caller who asks for rho and receives NaN would
///   reasonably conclude it was unavailable rather than trivial.
struct Greeks {
  double delta = kUndefined;
  double gamma = kUndefined;
  double vega = kUndefined;
  double theta = kUndefined;
  double rho = kUndefined;
};

/// Diagnostics common to every engine. Held BY VALUE inside each engine-specific
/// payload rather than inherited, so there is no base class and no slicing.
struct CommonDiagnostics {
  /// Wall clock seconds for the priced call only, measured with
  /// std::chrono::steady_clock. Not CPU time. Excludes input validation.
  double wall_time_seconds = kUndefined;

  /// Number of times a computation hit a domain boundary and had to do something
  /// about it: an FD grid boundary condition applied where its asymptotic
  /// justification is weak, a barrier projection, a knock-out. Zero is meaningful
  /// here (it means "never happened"), unlike a missing price.
  std::uint64_t boundary_events = 0;

  /// Number of times a surface or interpolant was queried outside its data
  /// support and had to extrapolate. CLAUDE.md forbids silent clamping; this
  /// counter, plus the explicit extrapolation policy in localvol.hpp, is how the
  /// library obeys that rule without making every off-support query throw.
  std::uint64_t extrapolation_events = 0;
};

/// Diagnostics for the closed-form path. Deliberately near-empty: an analytic
/// price has no grid, no paths and no iterations, and inventing zeros for those
/// fields would be a lie with exactly the shape of a fake common base class.
struct AnalyticDiagnostics {
  CommonDiagnostics common;
};

/// Diagnostics for the Monte Carlo engine. Phase 3 fills these.
struct McDiagnostics {
  CommonDiagnostics common;

  /// Number of independent replications actually averaged. With antithetic
  /// sampling this is the number of PAIRS, not the number of path evaluations.
  /// Conflating the two is how variance reduction ratios get accidentally
  /// inflated by a factor of two.
  std::uint64_t replications = 0;

  /// Total path evaluations, i.e. replications * (antithetic ? 2 : 1). This is
  /// the work done; \c replications is the statistical sample size.
  std::uint64_t paths_evaluated = 0;

  /// Time steps per path. 1 for the exact single-step flat-vol European case.
  std::uint64_t timesteps = 0;

  /// The seed actually used, echoed back so a run can be reproduced from its own
  /// output without consulting the caller's log.
  std::uint64_t seed = 0;

  /// Number of RNG streams (path blocks) used. Reproducibility depends on this,
  /// not on the thread count. See rng.hpp and NUMERICS N006.
  std::uint64_t rng_streams = 0;

  /// Achieved standard error of the reported estimator. Equal to
  /// PriceResult::standard_error; duplicated so the payload is self-contained
  /// when serialised to JSON in Phase 7.
  double achieved_standard_error = kUndefined;

  /// \f$\widehat{\mathrm{Var}}(\text{plain MC}) /
  ///    \widehat{\mathrm{Var}}(\text{this estimator})\f$, both PER REPLICATION.
  /// Greater than 1 means the variance reduction helped. kUndefined when no
  /// plain-MC reference variance was computed.
  double variance_reduction_ratio = kUndefined;

  /// Estimated optimal control variate coefficient
  /// \f$\hat\beta=\widehat{\mathrm{Cov}}(Y,X)/\widehat{\mathrm{Var}}(X)\f$.
  /// NUMERICS N008. kUndefined when no control variate was used.
  double control_variate_beta = kUndefined;

  /// Sample correlation \f$\hat\rho(Y,X)\f$ between payoff and control. The
  /// attainable variance ratio is \f$1/(1-\hat\rho^{2})\f$, so this number is the
  /// ceiling that variance_reduction_ratio should be judged against.
  double control_variate_correlation = kUndefined;

  /// Number of paths knocked out by the barrier; zero for non-barrier contracts.
  /// A knock-out rate of 0 or 1 means the barrier is irrelevant or certain and
  /// the price is uninformative -- worth seeing rather than inferring.
  std::uint64_t knocked_out_paths = 0;

  /// Number of calls into the LocalVolFn. In Phase 6 this is the multiplier on
  /// the Python-callable boundary-crossing cost, which is the number the handbook
  /// asks to be reported.
  std::uint64_t local_vol_evaluations = 0;
};

/// Diagnostics for the finite-difference engine. Phases 4 and 5 fill these.
struct FdDiagnostics {
  CommonDiagnostics common;

  /// Space nodes in the log-forward grid, including both boundary nodes.
  std::uint64_t space_nodes = 0;

  /// Time steps actually taken. May exceed the requested count when the timeline
  /// had to absorb monitoring dates; see fd.hpp and NUMERICS N018.
  std::uint64_t timesteps = 0;

  /// Fully implicit HALF steps used for Rannacher smoothing, summed over expiry
  /// and every monitoring date. NUMERICS N015.
  std::uint64_t rannacher_half_steps = 0;

  /// PSOR iterations summed over all time steps, and the worst single-step count.
  /// Both zero when the American solver was not used. NUMERICS N017.
  std::uint64_t psor_iterations_total = 0;
  std::uint64_t psor_iterations_max_per_step = 0;

  /// Whether the strike landed exactly on a grid node. This changes the observed
  /// convergence order of a kinked payoff, so it is a result, not a nicety.
  /// NUMERICS N012.
  bool strike_on_node = false;

  /// Whether the barrier level landed exactly on a grid node. If false on a
  /// barrier contract, the knock-out is applied at the wrong level by up to half
  /// a cell and space convergence degrades from \f$O(\Delta x^2)\f$ to
  /// \f$O(\Delta x)\f$. NUMERICS N018.
  bool barrier_on_node = false;

  /// Grid extent actually used, in log-forward units \f$x=\log(F/K)\f$.
  double x_min = kUndefined;
  double x_max = kUndefined;

  /// Uniform space and time steps actually used.
  double dx = kUndefined;
  double dt = kUndefined;

  /// Early exercise boundary, populated only for American contracts. Parallel
  /// arrays of equal length: boundary_times[i] is a time in years and
  /// boundary_forward[i] the critical forward level at that time. Empty when not
  /// extracted. Parallel std::vectors rather than a vector of pairs because
  /// Phase 6 hands these straight to numpy.
  std::vector<double> boundary_times;
  std::vector<double> boundary_forward;
};

/// The diagnostics payload carried by every PriceResult.
///
/// A variant, not one struct with unused fields. The three engines genuinely have
/// disjoint diagnostic vocabularies, and a flat struct in which an FD result
/// reports "paths = 0" is the same category of lie as a common engine base class:
/// it type-checks, and it is false.
using DiagnosticsPayload = std::variant<AnalyticDiagnostics, McDiagnostics, FdDiagnostics>;

static_assert(std::variant_size_v<DiagnosticsPayload> == 3,
              "DiagnosticsPayload and Method must stay in lockstep");
static_assert(static_cast<std::size_t>(Method::Analytic) == 0,
              "Method must index DiagnosticsPayload");
static_assert(static_cast<std::size_t>(Method::MonteCarlo) == 1,
              "Method must index DiagnosticsPayload");
static_assert(static_cast<std::size_t>(Method::FiniteDifference) == 2,
              "Method must index DiagnosticsPayload");

/// The one and only type any pricing function in this library returns.
///
/// No function in pricecore returns a bare double as a price. A bare double cannot
/// say how it was computed, cannot say how uncertain it is, and cannot be audited
/// afterwards -- and the argument of this whole project is that a number without an
/// error bar is not a result.
struct PriceResult {
  /// Present value in currency units, already discounted with
  /// MarketInputs::discount_factor.
  double value = kUndefined;

  /// Standard error of \c value.
  ///
  /// For Method::MonteCarlo this is \f$\hat{s}/\sqrt{n}\f$ over the \c
  /// replications independent replications, and it is the quantity every MC test
  /// in this repo asserts against.
  ///
  /// For Method::Analytic and Method::FiniteDifference this is kUndefined (NaN)
  /// and is EXPLICITLY MEANINGLESS. It is not zero. A deterministic method has no
  /// sampling error, but it does have a discretisation error, and a
  /// discretisation error is not a standard error and must never be reported as
  /// one: it does not shrink as \f$1/\sqrt{n}\f$, it is not a confidence
  /// statement, and averaging two of them does not reduce it. NUMERICS N002.
  double standard_error = kUndefined;

  Method method = Method::Analytic;

  /// Sensitivities, when the engine produced any. Absent (nullopt) when the
  /// caller did not ask for Greeks or the engine cannot supply them. A PRESENT
  /// Greeks may still contain kUndefined entries: the FD solver reads delta,
  /// gamma and theta off the grid but has no vega without a second solve.
  std::optional<Greeks> greeks;

  /// Engine-specific diagnostics. The alternative held always matches \c method;
  /// use the typed accessors below.
  DiagnosticsPayload diagnostics;
};

/// Typed diagnostics accessors. Each throws InvalidInputError if \c result was not
/// produced by the corresponding engine, so a mismatch is a loud, attributable
/// failure rather than a std::bad_variant_access from deep inside caller code.
const AnalyticDiagnostics &analytic_diagnostics(const PriceResult &result);
const McDiagnostics &mc_diagnostics(const PriceResult &result);
const FdDiagnostics &fd_diagnostics(const PriceResult &result);

/// Human-readable names, for exception messages, log lines and the Python
/// __repr__ in Phase 6.
std::string to_string(Method method);
std::string to_string(PayoffKind payoff);
std::string to_string(ExerciseStyle exercise);

} // namespace pricecore
