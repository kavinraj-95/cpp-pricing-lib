#pragma once

/// \file analytic.hpp
/// \brief Black-76 closed form and analytic Greeks. This is the ORACLE: every
///        other engine in this repository is verified against it, so its accuracy
///        is a ceiling on the accuracy of every numerical claim the project makes.
///
/// MODEL
///   Under the \f$T\f$-forward measure the forward is a driftless geometric
///   Brownian motion,
///   \f[
///     \frac{dF(t,T)}{F(t,T)} \;=\; \sigma\,dW_t^{T}, \qquad F(0,T)=F,
///   \f]
///   so \f$\log F_T \sim \mathcal{N}\!\bigl(\log F - \tfrac12\sigma^2 T,\;
///   \sigma^2 T\bigr)\f$ and every price below is a discounted expectation under
///   that law.
///
/// PRICES
///   With \f$D = D(0,T)\f$, \f$\sqrt{v}=\sigma\sqrt{T}\f$ and
///   \f[
///     d_1 = \frac{\log(F/K) + \tfrac12\sigma^2 T}{\sigma\sqrt{T}},
///     \qquad d_2 = d_1 - \sigma\sqrt{T},
///   \f]
///   \f[
///     \begin{aligned}
///       c &= D\,\bigl[F\,\Phi(d_1) - K\,\Phi(d_2)\bigr],
///     \\  p &= D\,\bigl[K\,\Phi(-d_2) - F\,\Phi(-d_1)\bigr],
///     \\  c_{\text{digital}} &= D\,Q\,\Phi(d_2),
///     \\  p_{\text{digital}} &= D\,Q\,\Phi(-d_2).
///     \end{aligned}
///   \f]
///
/// GREEKS (forward form; see pricecore::Greeks for the exact definitions/units)
///   \f[
///     \begin{aligned}
///       \Delta_c &= D\,\Phi(d_1), &\qquad \Delta_p &= -D\,\Phi(-d_1),
///     \\  \Gamma   &= \frac{D\,\varphi(d_1)}{F\,\sigma\sqrt{T}}, &
///       \mathcal{V} &= D\,F\,\varphi(d_1)\,\sqrt{T},
///     \\  \Theta_c &= -\,\frac{D\,F\,\varphi(d_1)\,\sigma}{2\sqrt{T}}
///                    \;+\; r\,D\,\bigl[F\Phi(d_1)-K\Phi(d_2)\bigr], &
///       \rho     &= -\,T\,V,
///     \end{aligned}
///   \f]
///   where \f$\varphi\f$ is the standard normal density and \f$r=-\log D / T\f$ is
///   the continuously compounded rate implied by the discount factor. Note that
///   \f$\Gamma\f$ and \f$\mathcal{V}\f$ are identical for call and put, and that
///   \f$\Theta\f$ carries the carry term because the forward is held fixed while
///   \f$T\f$ moves, which is the convention this library uses everywhere.
///
/// REFERENCES
///   F. Black, "The pricing of commodity contracts", Journal of Financial
///     Economics 3 (1976), 167-179, eq. (3).
///   J. C. Hull, "Options, Futures and Other Derivatives", 11th ed., section 18.8
///     ("Black's model") and Chapter 19 for the Greeks.
///   For the digitals: M. Rubinstein and E. Reiner, "Unscrambling the binary
///     confusion", Risk 4 (1991), 75-83.
///
/// UNITS: see types.hpp. Times in years ACT/365F, volatility annualised decimal,
/// money in one unspecified currency unit.
///
/// ORDER OF CONVERGENCE: none -- these are closed forms. Their error is entirely
/// the error of the normal CDF approximation (NUMERICS N003) plus floating point
/// cancellation in \f$d_1, d_2\f$; both are quantified below and both are
/// measured, not asserted, by tests/test_analytic.cpp.

#include "pricecore/payoff.hpp"
#include "pricecore/types.hpp"

namespace pricecore {

// ---------------------------------------------------------------------------
// Special functions
// ---------------------------------------------------------------------------

/// Standard normal cumulative distribution function,
/// \f$\Phi(x)=\tfrac12\,\mathrm{erfc}\!\bigl(-x/\sqrt{2}\bigr)\f$.
///
/// NUMERICS N003. Implemented on top of std::erfc rather than a polynomial
/// approximation (Hart 1968, Cody 1969, Abramowitz-Stegun 26.2.17), because
/// std::erfc is required by the C++ standard library and, on glibc, is accurate to
/// under 2 ulp over the whole real line -- roughly two orders of magnitude better
/// than the ~1e-7 of the Abramowitz-Stegun rational approximation and comparable
/// with Hart's ~1e-15 without our owning the coefficients. The \f$\mathrm{erfc}\f$
/// form (rather than \f$\tfrac12(1+\mathrm{erf}(x/\sqrt2))\f$) is chosen because
/// it does not lose relative precision in the far left tail, which is exactly
/// where a deep out-of-the-money price lives.
///
/// This returns a probability, not a price, which is why it may return a bare
/// double.
double normal_cdf(double x);

/// Standard normal density \f$\varphi(x)=e^{-x^2/2}/\sqrt{2\pi}\f$. Used by the
/// Greeks and by the FD boundary conditions.
double normal_pdf(double x);

// ---------------------------------------------------------------------------
// Prices
// ---------------------------------------------------------------------------

/// Closed-form Black-76 price for any contract analytic_support() accepts.
///
/// The returned PriceResult has \c method == Method::Analytic, \c standard_error
/// == kUndefined (a closed form has no sampling error; see types.hpp for why that
/// is NaN and not zero), \c greeks == nullopt, and an AnalyticDiagnostics payload
/// carrying only wall time.
///
/// DEGENERATE CASES -- handled as limits, not special-cased into wrongness:
///   - \f$\sigma\sqrt{T} \to 0^+\f$: \f$d_{1,2}\to\pm\infty\f$ according to the
///     sign of \f$\log(F/K)\f$ and the price tends to the discounted forward
///     intrinsic \f$D\,(F-K)^+\f$ for a call, \f$D\,(K-F)^+\f$ for a put, and to
///     \f$D\,Q\,\mathbf{1}\{F>K\}\f$ for the digital call. The implementation must
///     reach that limit continuously; it must NOT branch on
///     \f$\sigma\sqrt{T} < \epsilon\f$ and return the intrinsic, because that
///     introduces a discontinuity in vega exactly where an implied-vol solver
///     lives.
///   - \f$\sigma = 0\f$ exactly: admissible, returns the discounted intrinsic.
///   - \f$F = K\f$ exactly with \f$\sigma\sqrt{T}\to0\f$: the price tends to 0 and
///     the digital to \f$D\,Q/2\f$, the value of \f$\Phi(0)\f$. That half is a
///     genuine limit of the model, not a convention.
///   - \f$T \le 0\f$: rejected by validate(), never evaluated.
///
/// \throws InvalidInputError via validate() on a bad market or contract.
/// \throws UnsupportedContractError for UpAndOutCall or American exercise, which
///         have no closed form in this library. (A continuously monitored
///         up-and-out call does have a closed form -- Merton 1973, Reiner-Rubinstein
///         1991 -- but this library's barrier is DISCRETELY monitored, and the
///         Broadie-Glasserman-Kou continuity correction that bridges the two is
///         not built. Offering the continuous formula as if it answered the
///         discrete question is precisely the substitution this library refuses.)
/// \throws InvalidInputError if the volatility is a LocalVol callable: there is no
///         closed form under local volatility, and quietly using the callable's
///         value at \f$(0,0)\f$ as if it were a flat vol would be a fabrication.
PriceResult black76_price(const ContractSpec &contract, const MarketInputs &market);

/// Analytic Greeks for the same set of contracts. Every field of the returned
/// Greeks is populated; none is kUndefined.
///
/// Digitals: \f$\Delta = D\,Q\,\varphi(d_2)/(F\sigma\sqrt{T})\f$ and the
/// corresponding gamma are UNBOUNDED as \f$T\to0\f$ at \f$F=K\f$. That is the
/// correct answer, not a numerical defect, and it is why a digital is hedged as a
/// call spread in practice. The function does not cap it.
Greeks black76_greeks(const ContractSpec &contract, const MarketInputs &market);

/// Price and Greeks in one call, sharing \f$d_1, d_2\f$ and one \f$\Phi\f$
/// evaluation. Returns a PriceResult with \c greeks populated. This is what the
/// Python bindings expose, because two crossings of the pybind11 boundary to get
/// a price and its sensitivities is the sort of thing that shows up in a profile.
PriceResult black76_price_and_greeks(const ContractSpec &contract, const MarketInputs &market);

// ---------------------------------------------------------------------------
// Checks and capability
// ---------------------------------------------------------------------------

/// Put-call parity residual in forward form,
/// \f[
///   \text{residual} \;=\; c - p - D\,(F-K).
/// \f]
/// Exactly zero in the model; in floating point it should be at the level of
/// rounding in \f$D\,F\f$ and \f$D\,K\f$, i.e. a few ulp of the larger of the two.
/// tests/test_analytic.cpp asserts \f$|\text{residual}| < 10^{-14}\f$ relative to
/// \f$D\max(F,K)\f$ across a grid including extreme moneyness.
///
/// This returns a residual, not a price, hence the bare double.
///
/// \param strike Strike at which to test parity; the ContractSpec's own payoff
///               kind is irrelevant, so it is not taken.
double put_call_parity_residual(const MarketInputs &market, double strike);

/// Whether the closed form covers this contract, and if not, why. See
/// payoff.hpp::EngineSupport. Callers who want to know before they call, rather
/// than by catching, ask this.
EngineSupport analytic_support(const ContractSpec &contract);

} // namespace pricecore
