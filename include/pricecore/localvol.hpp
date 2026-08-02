#pragma once

/// \file localvol.hpp
/// \brief Interpolant over a Dupire local volatility surface produced by the
///        Handbook 01 Python reference implementation, and the coordinate
///        conversion that lets a forward-form engine query it.
///
/// WHAT THIS HEADER DOES AND DELIBERATELY DOES NOT DO
///   Handbook 01 (/home/kr95/Projects/Quant-Finance/volatility-surface-calibration)
///   calibrates a raw SVI slice per (expiry, root) in TOTAL IMPLIED VARIANCE,
///   \f[
///     w(k) \;=\; a + b\Bigl(\rho\,(k-m) + \sqrt{(k-m)^2+\varsigma^2}\Bigr),
///     \qquad k=\log(K/F(T)),\quad w=\sigma_{BS}^2\,T,
///   \f]
///   (Gatheral, "The Volatility Surface", 2006, section 3.4; Gatheral and Jacquier,
///   "Arbitrage-free SVI volatility surfaces", Quantitative Finance 14 (2014), eq.
///   2.1) and then differentiates it into a Dupire local volatility using
///   Gatheral's implied-variance form.
///
///   This library does NOT reimplement any of that. It consumes the RESULT: a
///   rectangular grid of local volatilities in \f$(t,k)\f$, handed across the
///   pybind11 boundary as numpy arrays in Phase 6. Three reasons, in order of
///   weight:
///     1. Phase 7's whole argument is that two INDEPENDENT implementations
///        agreeing is strong verification evidence. That argument is about the
///        PRICING engines. Reimplementing the calibration and the Dupire
///        differentiation in C++ would not strengthen it; it would add a second
///        surface, and then any pricing disagreement would be confounded with a
///        surface disagreement and neither could be attributed.
///     2. Dupire differentiation of a fitted surface is where the arbitrage
///        pathologies live -- Handbook 01's own ASSUMPTIONS row A014 records that
///        a slice failing Durrleman's butterfly condition yields a negative local
///        variance -- and that machinery, including the flags, belongs with the
///        calibration, once.
///     3. There is no JSON or Parquet reader here and there will not be one.
///        CLAUDE.md pins the dependency set to GoogleTest, pybind11 and Google
///        Benchmark; adding a parser to read Handbook 01's output would mean
///        adding a dependency to solve a problem Python has already solved.
///
/// COORDINATE CONVERSION -- the part that is easy to get silently wrong
///   NUMERICS N021. The engines simulate the forward to the OPTION expiry,
///   \f$F(t,T)\f$, and hand this surface \f$x=\log\bigl(F(t,T)/F(0,T)\bigr)\f$. The
///   surface is calibrated in \f$k_t=\log\bigl(S_t/F(0,t)\bigr)\f$, the
///   log-moneyness of the underlying against the \f$t\f$-forward. These are NOT the
///   same coordinate, and equating them is a modelling error of exactly the kind
///   this project exists to avoid.
///
///   With deterministic rates, \f$S_t = F(t,T)\,D(0,T)/D(0,t)\f$, and writing the
///   CARRY CURVE \f$C(u) \equiv F(0,u)\,D(0,u)\f$ (which is the dividend-adjusted
///   spot, \f$S_0e^{-qu}\f$, though this library never names \f$q\f$),
///   \f[
///     \boxed{\;k_t \;=\; x \;+\; \log\frac{C(T)}{C(t)}\;}
///   \f]
///   -- a purely deterministic, time-dependent SHIFT, expressible entirely in
///   forwards and discount factors, with no spot and no dividend yield anywhere,
///   so the Black-76 rule in CLAUDE.md is respected rather than worked around.
///
///   The shift vanishes, and \f$k_t \equiv x\f$, exactly when the carry curve is
///   flat, i.e. when the forward grows at the pure funding rate and there is no
///   dividend or repo spread. It does NOT vanish for an equity index, which is
///   precisely the asset Handbook 01 calibrates. Handbook 01's parity fit already
///   produces \f$F(0,u)\f$ and \f$D(0,u)\f$ per expiry (results/parity_fit_*.json,
///   fields "forward" and "discount"), so the curve this needs is data that
///   already exists and does not have to be invented.
///
/// UNITS AND CONVENTIONS
///   Times in years, ACT/365F, consistent with Handbook 01's A001/A008. Log
///   moneyness dimensionless. Local volatilities are ANNUALISED decimals.
///
/// ORDER OF CONVERGENCE
///   Bilinear interpolation is \f$O(h^2)\f$ in each coordinate for a \f$C^2\f$
///   surface. Note that this is the accuracy of the SURFACE QUERY only and is
///   independent of, and additional to, the \f$O(\Delta t)\f$ weak error of the
///   Euler scheme that consumes it.

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "pricecore/types.hpp"

namespace pricecore {

// ---------------------------------------------------------------------------
// The ingested grid
// ---------------------------------------------------------------------------

/// A rectangular Dupire local volatility surface plus the carry curve needed to
/// interpret it, exactly as produced by Handbook 01 and marshalled from numpy.
///
/// Plain data with public members and no invariants enforced by construction;
/// validate() is a separate, explicit step so that a caller assembling the struct
/// field by field from numpy arrays gets ONE diagnostic listing what is wrong,
/// rather than a throw from whichever setter happened to run first.
struct LocalVolGrid {
  /// Time nodes \f$t_0<t_1<\dots<t_{n_t-1}\f$ in years, strictly increasing,
  /// all \f$\ge 0\f$. Must have at least 2 entries.
  std::vector<double> times;

  /// Log-moneyness nodes \f$k_0<k_1<\dots<k_{n_k-1}\f$, strictly increasing,
  /// dimensionless, in the CALIBRATION coordinate \f$k=\log(K/F(t))\f$. Must have
  /// at least 2 entries. Shared across all time nodes -- this is a rectangular
  /// grid, not a ragged set of slices, because a ragged surface cannot be
  /// bilinearly interpolated without first being rectangularised, and doing that
  /// rectangularisation silently in C++ would hide a choice that belongs upstream.
  std::vector<double> log_moneyness;

  /// Local volatilities, ROW-MAJOR with time as the slow index:
  /// local_vol[i * log_moneyness.size() + j] is \f$\sigma_{\text{loc}}(t_i,k_j)\f$.
  /// Size must equal times.size() * log_moneyness.size(). Every entry must be
  /// finite and \f$\ge 0\f$. A negative entry -- the signature of a butterfly
  /// arbitrage upstream, Handbook 01 row A014 -- is rejected here, loudly, rather
  /// than being squared into a plausible number.
  std::vector<double> local_vol;

  /// Forward curve \f$F(0,t_i)\f$ at the SAME time nodes, currency units,
  /// strictly positive. Same length as \c times.
  std::vector<double> forward_curve;

  /// Discount curve \f$D(0,t_i)\f$ at the same time nodes, strictly positive and
  /// at most kMaxDiscountFactor. Same length as \c times. Together with
  /// \c forward_curve this is the carry curve \f$C(t)=F(0,t)D(0,t)\f$ of the
  /// coordinate conversion above.
  std::vector<double> discount_curve;

  /// Free-text provenance: the Handbook 01 snapshot timestamp and root, e.g.
  /// "SPY_20260731T142659Z". Carried through into diagnostics and the Phase 7
  /// cross-validation report so a price can be traced to the surface that made it.
  /// Never parsed.
  std::string provenance;
};

/// Validate a LocalVolGrid. Checks sizes, strict monotonicity of both axes,
/// finiteness and non-negativity of every local vol, positivity of both curves.
/// Throws InvalidInputError naming the first offending index and its value.
void validate(const LocalVolGrid &grid);

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

/// What to do when a query falls outside the grid's support. NUMERICS N020.
///
/// There is no "clamp" option that does nothing else. CLAUDE.md forbids silent
/// clamping; both options below are loud, one immediately and one by counting.
enum class ExtrapolationPolicy {
  /// Throw InvalidInputError naming the offending \f$(t,k)\f$ and the grid extent.
  /// Correct for a validation run where any off-support query means the grid was
  /// built too small and you want to know at once.
  Throw,

  /// Hold the nearest edge value (flat extrapolation in both coordinates) AND
  /// increment the extrapolation counter, which is surfaced in
  /// CommonDiagnostics::extrapolation_events on the PriceResult. Default, because
  /// a Monte Carlo with \f$10^7\f$ paths WILL send a handful of paths into the far
  /// tail of any finite grid, and throwing on the first of them makes the engine
  /// unusable while telling you nothing you could not learn from the count.
  ///
  /// Flat rather than linear extrapolation of the wings: the SVI wings are
  /// asymptotically linear in total variance, so a linear extrapolation of LOCAL
  /// variance in \f$k\f$ has no such justification and can drive local variance
  /// negative a short distance outside the grid, which is worse than being merely
  /// approximate.
  FlatEdgeWithCount
};

/// Interpolation configuration.
struct LocalVolConfig {
  ExtrapolationPolicy extrapolation = ExtrapolationPolicy::FlatEdgeWithCount;

  /// Apply the carry-curve shift \f$\log(C(T)/C(t))\f$ of NUMERICS N021.
  ///
  /// Defaults to true and there is no good reason to set it false except to
  /// MEASURE the size of the effect, which Phase 7 should do at least once: the
  /// difference between this being on and off is the dividend yield times the
  /// remaining time to expiry, and knowing that number is the difference between
  /// a modelling decision and a modelling accident.
  bool apply_carry_shift = true;
};

// ---------------------------------------------------------------------------
// The interpolant
// ---------------------------------------------------------------------------

/// Anchors the surface to one option expiry.
///
/// A LocalVolSurface instance serves exactly one contract, because the coordinate
/// conversion depends on the option's own expiry through \f$C(T)\f$. Making that a
/// construction parameter rather than a query parameter means the conversion is
/// fixed and checkable once per pricing run instead of being re-supplied \f$10^9\f$
/// times.
struct ExpiryAnchor {
  /// \f$T\f$ in years. Must lie within the grid's time range (or trigger the
  /// extrapolation policy).
  double time_to_expiry = kUndefined;
  /// \f$F(0,T)\f$, the same value as MarketInputs::forward.
  double forward_to_expiry = kUndefined;
  /// \f$D(0,T)\f$, the same value as MarketInputs::discount_factor.
  double discount_to_expiry = kUndefined;
};

/// Bilinear interpolant over the local volatility surface.
///
/// INTERPOLATION SCHEME (NUMERICS N019)
///   Bilinear in LOCAL VARIANCE \f$\sigma_{\text{loc}}^2\f$, linear in \f$k\f$ and
///   linear in \f$t\f$, with the square root taken at the end. Interpolating the
///   variance rather than the volatility keeps the interpolant non-negative by
///   construction (a convex combination of non-negative numbers is non-negative),
///   which a cubic spline does not, and it is the same space Handbook 01 calibrates
///   in, so the two sides of the boundary agree about what is being interpolated.
///   The cost is a visible kink in \f$\sigma_{\text{loc}}\f$ at every grid line;
///   that kink is invisible to a Monte Carlo, which only ever evaluates the
///   function, and would matter only to a scheme that differentiated it.
///
/// THREAD SAFETY (NUMERICS N019)
///   sigma() is const but increments an extrapolation counter, so a single
///   instance is NOT safe to query from several threads. The grid itself is held
///   through a shared_ptr-to-const and is never mutated, so COPYING this object is
///   cheap (two pointer copies and a few doubles) and each worker gets its own
///   counter. That is the intended parallel pattern: copy per worker, sum the
///   counters at the end. It is documented here rather than defended with an
///   atomic, because an atomic increment on the innermost loop of a Monte Carlo
///   would cost more than everything else this class does.
class LocalVolSurface {
public:
  /// Validates \c grid and \c anchor, then takes ownership of the grid.
  /// \throws InvalidInputError on an invalid grid, an anchor inconsistent with the
  ///         curves, or a non-positive forward/discount.
  LocalVolSurface(LocalVolGrid grid, ExpiryAnchor anchor, LocalVolConfig config);

  /// Local volatility at engine coordinates. This is the LocalVolFn contract:
  /// \c t in years, \c x the log-forward-moneyness
  /// \f$\log\bigl(F(t,T)/F(0,T)\bigr)\f$, return an annualised decimal.
  double sigma(double t, double x) const;

  /// The coordinate conversion of NUMERICS N021, exposed so it can be tested in
  /// isolation: returns \f$k_t = x + \log\bigl(C(T)/C(t)\bigr)\f$, or \f$x\f$
  /// unchanged when LocalVolConfig::apply_carry_shift is false.
  ///
  /// It is a public method precisely because it is the step most likely to be
  /// wrong and the step that would be least visible in a price.
  double calibration_moneyness(double t, double x) const;

  /// Bind to a LocalVolFn suitable for MarketInputs::vol.
  ///
  /// The returned std::function holds a COPY of this surface (cheap, see the
  /// thread-safety note), so it does not dangle if the original goes out of scope
  /// -- but it therefore has its OWN extrapolation counter. Read the count from
  /// the PriceResult diagnostics, which the engine populates, not from the surface
  /// object you constructed.
  LocalVolFn as_callable() const;

  /// Number of off-support queries THIS instance has served since construction or
  /// the last reset.
  std::uint64_t extrapolation_events() const;

  /// Reset the counter, e.g. between pricing runs that share a surface.
  void reset_extrapolation_events();

  /// Grid support, for diagnostics and for a caller who wants to check before
  /// querying rather than count afterwards.
  double min_time() const;
  double max_time() const;
  double min_log_moneyness() const;
  double max_log_moneyness() const;

  /// Provenance string carried from the LocalVolGrid.
  const std::string &provenance() const;

private:
  std::shared_ptr<const LocalVolGrid> grid_;
  ExpiryAnchor anchor_;
  LocalVolConfig config_;
  /// Carry value \f$C(T)=F(0,T)\,D(0,T)\f$ at the anchored expiry, precomputed.
  double carry_at_expiry_;
  mutable std::uint64_t extrapolation_events_;
};

/// Convenience: a flat, constant local volatility as a LocalVolFn.
///
/// Not a shortcut -- it is the fixture for tests/test_mc.cpp test 5, the one that
/// catches a drift-correction sign error by asserting that a CONSTANT local vol
/// callable reproduces the flat-vol engine to within Monte Carlo error. Having it
/// in the library rather than in the test file means the binding layer can expose
/// the same check from Python in Phase 6.
LocalVolFn constant_local_vol(double sigma);

} // namespace pricecore
