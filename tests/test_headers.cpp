// Interface contract tests for Phase 1.
//
// Phase 1 ships declarations only -- there is not a single function body in
// src/ yet -- so nothing here may CALL a pricecore function; doing so would fail
// to link. What can be checked, and is checked, is everything the headers assert
// about themselves: the exception hierarchy's shape, the Method/DiagnosticsPayload
// lockstep invariant, the value-semantics claims, and the documented default state
// of every aggregate (in particular that a freshly constructed PriceResult carries
// NaN, not zero).
//
// The per-header SELF-CONTAINMENT proof is not in this file: it is the seven
// one-line translation units in tests/headers/, each of which includes exactly one
// pricecore header, first and alone. They are compiled into this same target, so
// if this test binary builds, all seven headers are self-contained.

#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include <variant>

#include "pricecore/analytic.hpp"
#include "pricecore/fd.hpp"
#include "pricecore/localvol.hpp"
#include "pricecore/mc.hpp"
#include "pricecore/payoff.hpp"
#include "pricecore/rng.hpp"
#include "pricecore/types.hpp"

namespace {

using namespace pricecore;

// ---------------------------------------------------------------------------
// Compile-time interface contracts
// ---------------------------------------------------------------------------

// Requirement 4: one rooted exception hierarchy, rooted in std::runtime_error so
// that a caller who only knows the standard library still catches everything.
static_assert(std::is_base_of_v<std::runtime_error, PricecoreError>);
static_assert(std::is_base_of_v<PricecoreError, InvalidInputError>);
static_assert(std::is_base_of_v<PricecoreError, ConvergenceError>);
static_assert(std::is_base_of_v<PricecoreError, SchemeConfigurationError>);
static_assert(std::is_base_of_v<PricecoreError, UnsupportedContractError>);

// The four leaves are siblings, not a chain: catching one must not catch another.
static_assert(!std::is_base_of_v<InvalidInputError, SchemeConfigurationError>);
static_assert(!std::is_base_of_v<SchemeConfigurationError, InvalidInputError>);
static_assert(!std::is_base_of_v<InvalidInputError, ConvergenceError>);
static_assert(!std::is_base_of_v<InvalidInputError, UnsupportedContractError>);

// Requirement 1: Method indexes DiagnosticsPayload. types.hpp asserts this too;
// it is repeated here so the invariant is visible in the test suite as well as in
// the header, because it is the one thing that silently breaks if someone reorders
// the variant alternatives.
static_assert(std::variant_size_v<DiagnosticsPayload> == 3);
static_assert(
    std::is_same_v<std::variant_alternative_t<0, DiagnosticsPayload>, AnalyticDiagnostics>);
static_assert(std::is_same_v<std::variant_alternative_t<1, DiagnosticsPayload>, McDiagnostics>);
static_assert(std::is_same_v<std::variant_alternative_t<2, DiagnosticsPayload>, FdDiagnostics>);

// CLAUDE.md: value semantics. Every input and result type is copyable and
// movable, so nothing in this library needs an owning raw pointer.
static_assert(std::is_copy_constructible_v<MarketInputs>);
static_assert(std::is_copy_constructible_v<ContractSpec>);
static_assert(std::is_copy_constructible_v<PriceResult>);
static_assert(std::is_copy_constructible_v<McConfig>);
static_assert(std::is_copy_constructible_v<FdConfig>);
static_assert(std::is_copy_constructible_v<LocalVolGrid>);
static_assert(std::is_move_constructible_v<PriceResult>);
static_assert(std::is_move_constructible_v<LocalVolGrid>);

// The configuration structs are plain aggregates: designated-initialiser friendly,
// no hidden constructor logic, nothing that can throw while you are describing a
// run you have not started.
static_assert(std::is_aggregate_v<MarketInputs>);
static_assert(std::is_aggregate_v<ContractSpec>);
static_assert(std::is_aggregate_v<McConfig>);
static_assert(std::is_aggregate_v<FdConfig>);
static_assert(std::is_aggregate_v<PriceResult>);

// CLAUDE.md: double everywhere, no float. Spot-check the fields most likely to be
// narrowed by a careless edit.
static_assert(std::is_same_v<decltype(MarketInputs::forward), double>);
static_assert(std::is_same_v<decltype(MarketInputs::discount_factor), double>);
static_assert(std::is_same_v<decltype(MarketInputs::time_to_expiry), double>);
static_assert(std::is_same_v<decltype(PriceResult::value), double>);
static_assert(std::is_same_v<decltype(PriceResult::standard_error), double>);
static_assert(std::is_same_v<decltype(FdConfig::theta), double>);

// The local vol contract: (t, x) -> sigma, both double, returning double.
static_assert(std::is_same_v<LocalVolFn, std::function<double(double, double)>>);

// Requirement: every stochastic routine takes an explicit seed. NormalRng has no
// default constructor, so there is no way to obtain one without naming a seed.
static_assert(!std::is_default_constructible_v<NormalRng>);
static_assert(std::is_constructible_v<NormalRng, std::uint64_t>);

// The volatility specification is a closed choice of exactly two things, so
// "flat vol AND a surface" and "neither" are both unrepresentable.
static_assert(std::variant_size_v<VolSpec> == 2);
static_assert(std::is_same_v<std::variant_alternative_t<0, VolSpec>, FlatVol>);
static_assert(std::is_same_v<std::variant_alternative_t<1, VolSpec>, LocalVol>);

// ---------------------------------------------------------------------------
// Documented default state
// ---------------------------------------------------------------------------

TEST(PriceResultDefaults, UndefinedIsNaNAndNotZero) {
  EXPECT_TRUE(std::isnan(kUndefined));
  EXPECT_FALSE(kUndefined == 0.0);
  // NaN compares false against itself; that is the property the whole convention
  // rests on, so it is asserted rather than assumed.
  EXPECT_FALSE(kUndefined == kUndefined);
}

TEST(PriceResultDefaults, DeterministicStandardErrorIsNaNNotZero) {
  const PriceResult result{};
  EXPECT_TRUE(std::isnan(result.value));
  EXPECT_TRUE(std::isnan(result.standard_error));
  EXPECT_EQ(result.method, Method::Analytic);
  EXPECT_FALSE(result.greeks.has_value());
  EXPECT_EQ(result.diagnostics.index(), static_cast<std::size_t>(Method::Analytic));
}

TEST(PriceResultDefaults, EveryGreekStartsUndefined) {
  const Greeks greeks{};
  EXPECT_TRUE(std::isnan(greeks.delta));
  EXPECT_TRUE(std::isnan(greeks.gamma));
  EXPECT_TRUE(std::isnan(greeks.vega));
  EXPECT_TRUE(std::isnan(greeks.theta));
  EXPECT_TRUE(std::isnan(greeks.rho));
}

TEST(MarketInputsDefaults, NothingDefaultsToAPlausibleNumber) {
  const MarketInputs market{};
  EXPECT_TRUE(std::isnan(market.forward));
  EXPECT_TRUE(std::isnan(market.discount_factor));
  EXPECT_TRUE(std::isnan(market.time_to_expiry));
  // Default vol alternative is FlatVol, and its sigma is undefined -- a default
  // constructed MarketInputs must never be silently priceable.
  ASSERT_TRUE(std::holds_alternative<FlatVol>(market.vol));
  EXPECT_TRUE(std::isnan(std::get<FlatVol>(market.vol).sigma));
}

TEST(ContractSpecDefaults, BarrierAndCashAreAbsentByDefault) {
  const ContractSpec contract{};
  EXPECT_EQ(contract.payoff, PayoffKind::EuropeanCall);
  EXPECT_EQ(contract.exercise, ExerciseStyle::European);
  EXPECT_TRUE(std::isnan(contract.strike));
  EXPECT_TRUE(std::isnan(contract.cash_amount));
  EXPECT_FALSE(contract.barrier.has_value());
}

TEST(DiagnosticsDefaults, CountersStartAtZeroAndTimingsStartUndefined) {
  const CommonDiagnostics common{};
  EXPECT_EQ(common.boundary_events, 0u);
  EXPECT_EQ(common.extrapolation_events, 0u);
  EXPECT_TRUE(std::isnan(common.wall_time_seconds));

  const McDiagnostics mc{};
  EXPECT_EQ(mc.replications, 0u);
  EXPECT_TRUE(std::isnan(mc.variance_reduction_ratio));
  EXPECT_TRUE(std::isnan(mc.control_variate_beta));

  const FdDiagnostics fd{};
  EXPECT_EQ(fd.space_nodes, 0u);
  EXPECT_FALSE(fd.strike_on_node);
  EXPECT_FALSE(fd.barrier_on_node);
  EXPECT_TRUE(fd.boundary_times.empty());
  EXPECT_TRUE(fd.boundary_forward.empty());
}

// ---------------------------------------------------------------------------
// Documented configuration defaults (NUMERICS ids in the headers)
// ---------------------------------------------------------------------------

TEST(ConfigDefaults, MonteCarloDefaultsAreConservativeAndExplicit) {
  const McConfig config{};
  EXPECT_EQ(config.replications, 0u); // no default sample size: caller must choose
  EXPECT_EQ(config.timesteps, 1u);    // exact for flat-vol European
  EXPECT_EQ(config.seed, 0u);         // explicit and reproducible, never clock-based
  EXPECT_FALSE(config.antithetic);
  EXPECT_EQ(config.control_variate, ControlVariate::None);
  EXPECT_EQ(config.replications_per_stream, kDefaultReplicationsPerStream);
}

TEST(ConfigDefaults, FiniteDifferenceDefaultsMatchTheDocumentedScheme) {
  const FdConfig config{};
  EXPECT_DOUBLE_EQ(config.theta, 0.5);                                // Crank-Nicolson, N014
  EXPECT_EQ(config.rannacher_half_steps, kDefaultRannacherHalfSteps); // N015
  EXPECT_DOUBLE_EQ(config.grid_half_width_std_dev, kDefaultGridHalfWidthStdDev); // N011
  EXPECT_EQ(config.strike_placement, StrikePlacement::OnNode);                   // N012
  EXPECT_EQ(config.boundary, BoundaryCondition::LinearityZeroGamma);             // N013
  EXPECT_DOUBLE_EQ(config.psor_omega, kDefaultPsorOmega);                        // N017
  EXPECT_DOUBLE_EQ(config.psor_tolerance, kDefaultPsorTolerance);                // N017
  // Rannacher must be switchable OFF: Phase 4's deliverable is a plot of the
  // oscillation appearing without it.
  FdConfig plain = config;
  plain.rannacher_half_steps = 0;
  EXPECT_EQ(plain.rannacher_half_steps, 0u);
}

TEST(ConfigDefaults, LocalVolExtrapolationIsCountedNeverSilent) {
  const LocalVolConfig config{};
  EXPECT_EQ(config.extrapolation, ExtrapolationPolicy::FlatEdgeWithCount); // N020
  EXPECT_TRUE(config.apply_carry_shift);                                   // N021
}

TEST(ConfigDefaults, TolerancesAreNamedConstantsNotLiterals) {
  EXPECT_GT(kScheduleTolerance, 0.0);
  EXPECT_LT(kScheduleTolerance, 1.0e-9);
  EXPECT_GT(kMaxDiscountFactor, 1.0); // negative rates are admissible; N023
  EXPECT_LT(kMaxDiscountFactor, 2.0);
}

} // namespace
