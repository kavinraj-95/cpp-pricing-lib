#pragma once

/// \file rng.hpp
/// \brief Uniform generator, inverse-CDF normal transform, and the seeding /
///        stream-splitting policy that makes every Monte Carlo run in this
///        repository reproducible bit-for-bit.
///
/// REPRODUCIBILITY CONTRACT (the whole point of this header)
///   Given the same seed, the same McConfig and the same inputs, mc_price()
///   returns bit-identical results, and it does so INDEPENDENTLY OF THE NUMBER OF
///   THREADS. That is only achievable if the assignment of random numbers to paths
///   is fixed by the configuration rather than by the scheduler, which is what the
///   block/stream policy below buys. See NUMERICS N006.
///
///   There is no default seed, no seeding from std::random_device, and no seeding
///   from the clock, anywhere in this library. A stochastic routine that can
///   produce a number you cannot reproduce is not a measurement.
///
/// UNITS: none. Everything here is dimensionless.
///
/// ORDER OF CONVERGENCE: not applicable to the generator itself. The Monte Carlo
/// estimators built on it converge at \f$O(n^{-1/2})\f$ in the number of
/// replications; see mc.hpp.
///
/// A NOTE ON std::span
///   CLAUDE.md asks for std::span views over pointer-plus-length. std::span is
///   C++20 and this project is pinned to C++17, so the buffer-filling entry points
///   below take \c std::vector<double>& . This is a language-version constraint,
///   not a design preference; it is flagged in docs/design_interfaces.md as a thing
///   to revisit if the standard is raised.

#include <cstdint>
#include <random>
#include <vector>

namespace pricecore {

// ---------------------------------------------------------------------------
// Normal transform
// ---------------------------------------------------------------------------

/// Inverse standard normal CDF, \f$\Phi^{-1}(u)\f$ for \f$u\in(0,1)\f$.
///
/// NUMERICS N004. Implemented as Acklam's rational approximation (P. J. Acklam,
/// "An algorithm for computing the inverse normal cumulative distribution
/// function", 2003) followed by ONE Halley refinement step using std::erfc:
/// \f[
///   e = \tfrac12\,\mathrm{erfc}\!\left(\frac{-x}{\sqrt 2}\right) - u,
///   \qquad
///   t = e\,\sqrt{2\pi}\,e^{x^2/2},
///   \qquad
///   x \leftarrow x - \frac{t}{1 + x\,t/2}.
/// \f]
/// Acklam alone has a relative error below \f$1.15\times10^{-9}\f$ over the whole
/// open interval; the single Halley step (cubic convergence) takes that to full
/// double precision, ~1e-15 relative, at the cost of one erfc and one exp.
///
/// WHY INVERSE TRANSFORM AND NOT BOX-MULLER
///   Inverse transform is a monotone bijection from one uniform to one normal. Two
///   consequences that matter here: (1) it composes with a low-discrepancy
///   sequence, so swapping std::mt19937_64 for Sobol later is a change of uniform
///   source and nothing else, whereas Box-Muller's polar mixing of two uniforms
///   destroys the equidistribution properties Sobol is bought for; (2) it makes
///   the antithetic pairing exact and trivial, since \f$\Phi^{-1}(1-u) =
///   -\Phi^{-1}(u)\f$ identically, so an antithetic pair costs one inversion, not
///   two. The price is one erfc/exp per draw against Box-Muller's amortised
///   sqrt/log/trig, i.e. inverse transform is somewhat slower per normal -- and
///   that cost is what buys the two properties above.
///
/// \param u Must be strictly inside (0,1). NUMERICS N005 guarantees the uniform
///          source never produces 0 or 1, so this is an internal invariant.
/// \throws InvalidInputError if u is outside (0,1) or non-finite. It does NOT
///         clamp to an epsilon: a 0 arriving here means the uniform source is
///         broken and silently returning -8.2 would hide that.
double inverse_normal_cdf(double u);

// ---------------------------------------------------------------------------
// Seeding and stream splitting
// ---------------------------------------------------------------------------

/// Default number of replications per RNG stream. NUMERICS N006.
///
/// Chosen at 2^16 = 65536 as a compromise: large enough that the per-stream seed
/// derivation and generator warm-up (std::mt19937_64 has a 2.5 kB state) is
/// negligible amortised cost, small enough that a 10^7-path run splits into ~150
/// streams and therefore load-balances over any plausible core count without the
/// block size having to change. Because the block size is CONFIGURATION and enters
/// the stream derivation, changing it changes the numbers -- deliberately, and
/// visibly, since McDiagnostics reports rng_streams.
inline constexpr std::uint64_t kDefaultReplicationsPerStream = 65536;

/// Derive the seed for stream \c stream_index from the run's base seed.
///
/// NUMERICS N006. Uses SplitMix64 (Steele, Lea and Flood, "Fast splittable
/// pseudorandom number generators", OOPSLA 2014) applied to
/// \f$\text{base\_seed} + \gamma\cdot(\text{stream\_index}+1)\f$ with
/// \f$\gamma\f$ the golden-ratio odd constant 0x9E3779B97F4A7C15.
///
/// Why not simply \c base_seed + stream_index: std::mt19937_64's initialisation
/// from a single 64-bit value is a linear recurrence, and nearby seeds produce
/// state vectors that are close in the generator's linear algebra. The classic
/// symptom is correlated leading output between streams seeded 1, 2, 3, ...,
/// which in a Monte Carlo means correlated blocks of paths and a standard error
/// that is quietly too small. SplitMix64 is a bijective avalanche mix, so
/// consecutive stream indices are decorrelated before the Mersenne Twister ever
/// sees them.
///
/// \param base_seed    The run's explicit seed. Any value, including 0.
/// \param stream_index 0-based index of the block of replications.
std::uint64_t derive_stream_seed(std::uint64_t base_seed, std::uint64_t stream_index);

// ---------------------------------------------------------------------------
// The generator
// ---------------------------------------------------------------------------

/// Uniform and normal variate source for one stream.
///
/// NUMERICS N005. Wraps std::mt19937_64 (Matsumoto and Nishimura, 1998; the
/// 64-bit variant of MT19937).
///
/// WHY MERSENNE TWISTER IS ACCEPTABLE HERE
///   Period \f$2^{19937}-1\f$, 623-dimensional equidistribution to 32 bits, it is
///   in the standard library so there is nothing to vendor and nothing to get
///   wrong, and it is the generator the Python reference implementation's NumPy
///   legacy path also uses, which makes cross-language debugging tractable.
///
/// ITS KNOWN DEFICIENCIES, STATED RATHER THAN DISCOVERED LATER
///   - It is a linear recurrence over GF(2). It fails the linear-complexity and
///     matrix-rank tests in TestU01 BigCrush, and it is trivially predictable from
///     624 consecutive outputs. Neither matters for pricing; both would matter for
///     anything cryptographic.
///   - It has a large state (2.5 kB) with slow escape from a low-entropy seed,
///     which is exactly why derive_stream_seed() avalanches the seed first.
///   - It is NOT a low-discrepancy sequence. Monte Carlo built on it converges at
///     \f$O(n^{-1/2})\f$, full stop. For a smooth, low effective dimension payoff a
///     Sobol sequence with a good direction-number set can approach
///     \f$O(n^{-1}\log^d n)\f$; that is a real factor-of-hundreds difference at
///     fixed accuracy and is the main reason to consider replacing it.
///   - It is not counter-based, so it cannot jump ahead cheaply. Parallel use
///     therefore requires the per-stream seeding policy above rather than a
///     leapfrog or skip-ahead.
///
/// WHY THIS IS A CONCRETE CLASS AND NOT AN INTERFACE
///   CLAUDE.md forbids abstraction without a second instantiation in the repo
///   today. There is exactly one generator today. When Sobol arrives it will be
///   the second instantiation and it will motivate the abstraction, and at that
///   point the abstraction will be designed against two real implementations
///   instead of one imagined one. Note also that a Sobol source is NOT
///   substitutable for this class behind a common interface anyway: it needs the
///   dimension index of each draw, which a stateful next_normal() cannot supply.
///   Designing that interface today, with one implementation, would almost
///   certainly produce the wrong interface.
class NormalRng {
public:
  /// Construct a stream. There is no default constructor: a seed is mandatory.
  explicit NormalRng(std::uint64_t seed);

  /// Next uniform in the OPEN interval (0,1).
  ///
  /// NUMERICS N005. The 64-bit generator output \f$x\f$ is mapped by
  /// \f$u = (x + \tfrac12)\cdot 2^{-64}\f$, which lands strictly inside (0,1) for
  /// every one of the \f$2^{64}\f$ possible outputs. The naive \f$x\cdot2^{-64}\f$
  /// can return exactly 0 (probability \f$2^{-64}\f$ per draw, i.e. once every
  /// ~600 years of continuous drawing, i.e. exactly the sort of bug that surfaces
  /// in production and never in testing) and \f$\Phi^{-1}(0)=-\infty\f$ would then
  /// poison a path. The half-shift removes the possibility rather than guarding
  /// against it.
  double next_uniform();

  /// Next standard normal variate, \f$\Phi^{-1}(\text{next\_uniform()})\f$.
  double next_normal();

  /// Fill \c out with out.size() standard normal variates. Does not resize.
  /// Provided because the MC engine wants a whole path's worth of normals
  /// contiguously; a std::span in C++20.
  void fill_normals(std::vector<double> &out);

  /// The seed this stream was constructed with, echoed for diagnostics.
  std::uint64_t seed() const;

  /// Number of uniforms drawn so far. Used by tests to assert that antithetic
  /// sampling really does halve the draw count, which is the cheap way to catch a
  /// pairing that silently re-draws.
  std::uint64_t draws() const;

private:
  std::mt19937_64 engine_;
  std::uint64_t seed_;
  std::uint64_t draws_;
};

} // namespace pricecore
