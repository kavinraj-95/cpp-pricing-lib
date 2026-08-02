#pragma once

/// \file mc.hpp
/// \brief Monte Carlo engine: log-Euler on the forward, antithetic variates, and a
///        control variate whose coefficient is ESTIMATED.
///
/// SCHEME
///   Under the \f$T\f$-forward measure the forward is a driftless martingale
///   (analytic.hpp), so the log-Euler step on the log-forward
///   \f$X_t=\log F(t,T)\f$ is
///   \f[
///     X_{t_{n+1}} \;=\; X_{t_n}
///        \;-\; \tfrac12\,\sigma(t_n, X_{t_n}-X_0)^2\,\Delta t_n
///        \;+\; \sigma(t_n, X_{t_n}-X_0)\,\sqrt{\Delta t_n}\;Z_n,
///     \qquad Z_n \sim \mathcal{N}(0,1)\ \text{i.i.d.}
///   \f]
///   NUMERICS N009. The \f$-\tfrac12\sigma^2\Delta t\f$ term is the Ito correction
///   that keeps \f$F\f$ a martingale, i.e. \f$\mathbb{E}[F_T]=F_0\f$. Getting its
///   SIGN wrong is the single most common bug in this kind of code, it produces a
///   price that is wrong by a plausible-looking few percent, and tests/test_mc.cpp
///   test 5 exists specifically to catch it: a LocalVolFn that returns a constant
///   must reproduce the flat-vol engine to within Monte Carlo error.
///
/// CONVERGENCE, THE TWO KINDS
///   1. STATISTICAL: the standard error of the mean falls as \f$O(n^{-1/2})\f$ in
///      the number of replications, with the constant set by the payoff's variance
///      and reduced by the variance-reduction machinery below. This is the error
///      the engine REPORTS.
///   2. DISCRETISATION (weak) error of the Euler-Maruyama scheme in the number of
///      time steps: \f$O(\Delta t)\f$ in general. This error is NOT reported and
///      is NOT part of the standard error. Two special cases matter here:
///      - Flat volatility, path-independent payoff: the log-Euler step is EXACT
///        for any \f$\Delta t\f$ because the exact solution is lognormal, so with
///        McConfig::timesteps == 1 there is zero discretisation error and the only
///        error is statistical. This is the configuration in which MC is compared
///        against the closed form.
///      - Discrete barrier: the payoff only ever inspects the path at the
///        monitoring dates, so if the timeline contains every monitoring date the
///        discrete-monitoring feature itself introduces no additional bias --
///        the remaining bias is the local-vol Euler bias only.
///
/// REFERENCES
///   P. Glasserman, "Monte Carlo Methods in Financial Engineering", Springer 2004:
///     section 3.3 (control variates, and the bias of an estimated coefficient),
///     section 4.2 (antithetics), section 6.4 (Euler discretisation and weak order).
///   P. Boyle, M. Broadie, P. Glasserman, "Monte Carlo methods for security
///     pricing", J. Economic Dynamics and Control 21 (1997), 1267-1321.
///
/// UNITS: see types.hpp.

#include <cstdint>

#include "pricecore/payoff.hpp"
#include "pricecore/rng.hpp"
#include "pricecore/types.hpp"

namespace pricecore {

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

/// Which control variate to use, if any.
///
/// A closed enum for the same reason PayoffKind is: there is exactly one control
/// today, and the set of sensible controls is not open-ended.
enum class ControlVariate {
  /// No control variate. The estimator is the plain sample mean.
  None,

  /// Use the discounted Black-76 European payoff with the SAME strike and the
  /// SAME driving noise as the control \f$X\f$, whose expectation
  /// \f$\mathbb{E}[X]\f$ is known exactly from analytic.hpp.
  ///
  /// For a European contract under flat vol this control is perfectly correlated
  /// with the payoff and the estimator collapses to the closed form -- which is a
  /// useless price but an excellent test that the machinery is wired correctly.
  /// Its real use is the local-vol and barrier cases, where correlation is high
  /// but not 1.
  AnalyticEuropean
};

/// Monte Carlo engine configuration. Every knob that changes a number is here;
/// nothing that changes a number is hardcoded in the implementation.
struct McConfig {
  /// Number of independent replications. With \c antithetic == true this is the
  /// number of PAIRS and the engine evaluates 2 * replications paths. Reported
  /// separately in McDiagnostics so a variance ratio can never be accidentally
  /// doubled.
  std::uint64_t replications = 0;

  /// Time steps per path over \f$[0,T]\f$.
  ///
  /// 1 is correct and exact for a path-independent payoff under flat volatility.
  /// For local volatility or a barrier this must be large enough to resolve the
  /// dynamics; for a barrier the engine additionally INSERTS every monitoring
  /// date into the timeline, so the realised step count can exceed this value and
  /// the realised steps are not uniform. McDiagnostics::timesteps reports what was
  /// actually used.
  std::uint64_t timesteps = 1;

  /// The run's seed. Mandatory, explicit, no default that is silently "random".
  /// A run seeded 0 is a legitimate, reproducible run.
  std::uint64_t seed = 0;

  /// Antithetic variates: for each replication, evaluate the path driven by
  /// \f$(Z_1,\dots,Z_m)\f$ and the path driven by \f$(-Z_1,\dots,-Z_m)\f$ and
  /// average the two payoffs into ONE replication.
  ///
  /// NUMERICS N007. This reduces variance when the payoff is a monotone function
  /// of the driving noise, because the two legs are then negatively correlated.
  /// It does NOT help, and can actively hurt (it costs 2x the work for a variance
  /// reduction below 2x), when the payoff is close to a SYMMETRIC function of the
  /// noise -- a straddle, or a digital struck near the forward, where the two legs
  /// are positively correlated. The engine does not detect this and does not
  /// second-guess the caller; it reports the achieved variance ratio and lets the
  /// number say so.
  bool antithetic = false;

  ControlVariate control_variate = ControlVariate::None;

  /// Compute a plain-MC reference variance so that
  /// McDiagnostics::variance_reduction_ratio can be filled in.
  ///
  /// This is a configuration flag and not always-on because the honest way to get
  /// the reference is to accumulate the uncontrolled, non-antithetic payoff
  /// statistics alongside the real estimator, which costs bookkeeping on every
  /// path. When false, variance_reduction_ratio is kUndefined -- not 1.0.
  bool measure_variance_reduction = true;

  /// Replications per RNG stream. See rng.hpp / NUMERICS N006. This value enters
  /// the stream seeding and therefore changes the numbers; it is configuration, so
  /// that a reproduced run reproduces exactly.
  std::uint64_t replications_per_stream = kDefaultReplicationsPerStream;
};

// ---------------------------------------------------------------------------
// Entry points
// ---------------------------------------------------------------------------

/// Whether the MC engine can price this contract, and if not, why.
///
/// Today:
///   - EuropeanCall, EuropeanPut, CashOrNothingCall, CashOrNothingPut,
///     UpAndOutCall with European exercise: Supported.
///   - Any payoff with ExerciseStyle::American: Unsupported. American Monte Carlo
///     needs a regression-based continuation estimate (Longstaff-Schwartz), which
///     is a different algorithm with a different bias structure, not a flag on
///     this one. The FD engine prices American exercise; that asymmetry is
///     deliberate and is the point of not having a common engine base class.
///   - PathDependence::PathFunctional: Supported in principle (Monte Carlo does
///     not care), but no such payoff exists in the enum today, so the query
///     returns Supported and the switch in the engine is exhaustive.
EngineSupport mc_support(const ContractSpec &contract);

/// Price a contract by Monte Carlo.
///
/// Returns a PriceResult with \c method == Method::MonteCarlo, a MEANINGFUL
/// \c standard_error, \c greeks == nullopt (pathwise and likelihood-ratio Greeks
/// are not built), and an McDiagnostics payload carrying replications, path
/// evaluations, realised timesteps, seed, stream count, achieved standard error,
/// variance reduction ratio, the estimated control coefficient and its sample
/// correlation, knocked-out path count, local-vol evaluation count and wall time.
///
/// THE CONTROL VARIATE COEFFICIENT
///   NUMERICS N008. With payoff \f$Y\f$ and control \f$X\f$ of known mean
///   \f$\mu_X\f$, the controlled estimator is
///   \f[
///     \hat\theta_\beta \;=\; \overline{Y} - \beta\,\bigl(\overline{X}-\mu_X\bigr),
///     \qquad
///     \beta^\star \;=\; \frac{\mathrm{Cov}(Y,X)}{\mathrm{Var}(X)},
///   \f]
///   which attains \f$\mathrm{Var}(\hat\theta_{\beta^\star}) =
///   (1-\rho_{XY}^2)\,\mathrm{Var}(\overline{Y})\f$. The coefficient is ESTIMATED
///   from the sample, never set to 1. Setting \f$\beta=1\f$ is optimal only when
///   \f$\mathrm{Cov}(Y,X)=\mathrm{Var}(X)\f$, which for a barrier option against a
///   vanilla control is simply false, and a badly chosen \f$\beta\f$ can INCREASE
///   variance -- the parabola \f$\mathrm{Var}(\beta)\f$ exceeds
///   \f$\mathrm{Var}(0)\f$ for \f$\beta > 2\beta^\star\f$.
///
///   Estimating \f$\beta\f$ from the same sample used for the estimate introduces
///   an \f$O(1/n)\f$ bias, because \f$\hat\beta\f$ and \f$\overline{X}-\mu_X\f$ are
///   not independent. At \f$n\ge10^5\f$ that bias is far below the standard error,
///   which is \f$O(n^{-1/2})\f$, so it is dominated and this implementation accepts
///   it rather than paying for a split-sample or jackknife estimator. This is a
///   deliberate trade and it is recorded so that it is not rediscovered as a
///   surprise: at small \f$n\f$ the bias is real.
///
/// \throws InvalidInputError on bad market, contract or configuration (zero
///         replications, zero timesteps, an empty LocalVolFn).
/// \throws UnsupportedContractError when mc_support() says Unsupported.
PriceResult mc_price(const ContractSpec &contract, const MarketInputs &market,
                     const McConfig &config);

} // namespace pricecore
