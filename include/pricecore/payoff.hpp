#pragma once

/// \file payoff.hpp
/// \brief The single payoff description that BOTH engines consume, plus the
///        structural queries that make the engines' different domains explicit.
///
/// WHY THIS IS FREE FUNCTIONS OVER A CLOSED ENUM AND NOT A FUNCTOR HIERARCHY
///   The repo layout comment calls these "payoff functors". They are not. A
///   virtual \c operator()(double) would give an open product set at the cost of
///   an indirect call in the innermost loop of both engines and, far worse, of
///   losing the compiler's exhaustiveness check when a product is added. With
///   three products the closed enum in types.hpp plus a \c switch with no \c
///   default means -Wall's -Wswitch (with -Werror) points at every site that must
///   change. That trade flips at fifty products; see docs/design_interfaces.md,
///   requirement 5.
///
/// HOW ONE DESCRIPTION SERVES TWO ENGINES
///   Every payoff in this library decomposes into exactly three STATE-LOCAL
///   pieces, none of which needs to know whether it is being evaluated along a
///   path or across a grid layer:
///
///     1. terminal_payoff(contract, F_T)   -- the terminal condition
///          MC: applied once to the terminal state of each path.
///          FD: applied node-by-node to seed the terminal time layer.
///
///     2. exercise_value(contract, F)      -- the early-exercise / intrinsic value
///          MC: unused for European; needs regression for American (not built).
///          FD: the obstacle in the linear complementarity problem (Phase 5).
///
///     3. is_knocked_out(contract, F)      -- the monitoring predicate
///          MC: evaluated at each monitoring date along a path.
///          FD: applied as a projection to the whole layer at each monitoring
///              date, which is legitimate precisely because the predicate depends
///              only on the CURRENT state, never on the history.
///
///   Point 3 is the entire reason the discretely monitored up-and-out call is
///   priceable by a one-dimensional PDE at all. It is also exactly where the
///   abstraction ends: see fd_support() in fd.hpp and the "what the FD solver
///   cannot consume" section of docs/design_interfaces.md.
///
/// All functions here are pure, take no market state beyond the forward level at
/// which they are evaluated, and throw only InvalidInputError on a mis-specified
/// contract.

#include <cstdint>
#include <string>

#include "pricecore/types.hpp"

namespace pricecore {

// ---------------------------------------------------------------------------
// Payoff evaluation (the three state-local pieces)
// ---------------------------------------------------------------------------

/// Terminal (expiry) payoff, undiscounted, as a function of the terminal forward.
///
/// \f[
/// \begin{aligned}
///   \text{EuropeanCall:}      &\quad (F_T-K)^+
///     \\ \text{EuropeanPut:}       &\quad (K-F_T)^+
///     \\ \text{CashOrNothingCall:} &\quad Q\,\mathbf{1}\{F_T > K\}
///     \\ \text{CashOrNothingPut:}  &\quad Q\,\mathbf{1}\{F_T < K\}
///     \\ \text{UpAndOutCall:}      &\quad (F_T-K)^+
/// \end{aligned}
/// \f]
///
/// NOTE the last line. For UpAndOutCall this returns the SURVIVING payoff only.
/// It knows nothing about the barrier: knock-out is applied separately, by the
/// engine, at the monitoring dates, via is_knocked_out(). Folding the barrier in
/// here would make the function path-dependent and would silently break the FD
/// solver, which calls it once at expiry and never again.
///
/// \param contract           Payoff description; must already have passed validate().
/// \param forward_at_expiry  \f$F_T > 0\f$, currency units.
/// \return Undiscounted payoff in currency units.
/// \throws InvalidInputError if forward_at_expiry is non-finite or non-positive.
double terminal_payoff(const ContractSpec &contract, double forward_at_expiry);

/// Value of exercising immediately at forward level \f$F\f$, undiscounted, i.e.
/// the obstacle \f$\psi(F)\f$ in the American linear complementarity problem.
///
/// For every payoff currently in the library this coincides with
/// terminal_payoff(), because none of them has a time-dependent exercise value.
/// It is a separate function anyway so that Phase 5's LCP code reads as the
/// mathematics does, \f$\max(\mathcal{L}V,\;0)\f$ against \f$V-\psi\f$, and so
/// that a future contract with a time-dependent obstacle does not have to
/// retrofit the concept.
///
/// \throws UnsupportedContractError for a knocked-out-region query on
///         UpAndOutCall, where "exercise" above the barrier is not defined.
double exercise_value(const ContractSpec &contract, double forward);

/// The monitoring predicate: is the contract knocked out given ONLY the current
/// forward level?
///
/// \f$\mathbf{1}\{F \ge B\}\f$ for UpAndOutCall, \c false for every other payoff.
///
/// The comparison is \c >= , not \c > : touching the barrier knocks out. That is a
/// convention, it is not universal, and it changes the price of a contract whose
/// monitoring grid can land exactly on the level; it is stated here rather than
/// buried in an engine. NUMERICS N018.
///
/// This function takes no time argument on purpose. WHETHER a given time is a
/// monitoring date is the schedule's business (BarrierSpec::monitoring_times) and
/// belongs to the engine's timeline logic; WHAT happens at such a date is this
/// predicate. Keeping them apart is what lets the FD solver apply the same rule to
/// an entire grid layer that the MC engine applies to one path.
bool is_knocked_out(const ContractSpec &contract, double forward);

/// Payoff received when the barrier is breached, undiscounted: the rebate
/// \f$R\f$, or 0.0 for a non-barrier contract. Paid at expiry, per BarrierSpec.
double knock_out_value(const ContractSpec &contract);

// ---------------------------------------------------------------------------
// Structural queries (how each engine decides what it can do)
// ---------------------------------------------------------------------------

/// How the payoff depends on the path.
///
/// This is the classification that decides whether a one-dimensional backward PDE
/// can price a contract at all, so it is a first-class type rather than a comment.
enum class PathDependence {
  /// The payoff is a function of \f$F_T\f$ alone. One space dimension, one
  /// terminal condition, nothing else. European call/put and both digitals.
  None,

  /// The payoff depends on the path only through a predicate on the CURRENT state
  /// evaluated at a finite set of known dates. The augmented state is
  /// \f$(F_t,\ \text{alive})\f$ and the "alive" component is a single bit that a
  /// backward solver represents by killing part of the domain rather than by
  /// adding a dimension. Discretely monitored up-and-out call.
  DiscreteStateMonitored,

  /// The payoff depends on a functional of the whole path that cannot be
  /// recovered from the current state -- a running arithmetic average, a running
  /// maximum, a realised variance. A backward PDE needs one extra dimension per
  /// such functional. NOTHING in this library is of this kind today; the
  /// enumerator exists so that fd_support() has something honest to reject, and
  /// so that adding an Asian option is a compile error at every switch rather
  /// than a wrong number.
  PathFunctional
};

/// Classify a contract. Pure function of the ContractSpec.
PathDependence path_dependence(const ContractSpec &contract);

/// Smoothness of the terminal condition, which is what determines how badly
/// Crank-Nicolson misbehaves and therefore how much Rannacher smoothing is needed.
/// NUMERICS N012, N015.
enum class TerminalRegularity {
  /// Continuous with a discontinuous first derivative at the strike: the vanilla
  /// kink \f$(F-K)^+\f$. Plain Crank-Nicolson leaves visible oscillation in
  /// gamma; two implicit half-step pairs (four half steps) restore it.
  Kinked,

  /// Discontinuous in value at the strike: the cash-or-nothing digitals. Strictly
  /// worse than a kink -- the high-frequency content of a jump is larger and it
  /// pollutes delta, not just gamma. Node placement matters more here (a digital
  /// is best resolved with the strike MID-CELL, the opposite of the vanilla
  /// preference) and more Rannacher steps may be needed.
  Discontinuous
};

/// Regularity of terminal_payoff() for this contract. Note this describes the
/// TERMINAL condition only; a discrete barrier re-introduces a value
/// discontinuity at every monitoring date, which is a separate problem handled by
/// the FD timeline (NUMERICS N018), not by this classification.
TerminalRegularity terminal_regularity(const ContractSpec &contract);

/// Verdict of an engine's capability query.
///
/// There is one shared verdict TYPE but there is deliberately no shared engine
/// base class. Both engines answer the same question -- "can you price this?" --
/// and it would be perverse to answer it in two incompatible vocabularies; that
/// is not the same as pretending the engines are interchangeable.
enum class SupportLevel {
  /// The engine prices this contract at its documented order of convergence with
  /// no caveats.
  Supported,

  /// The engine prices this contract, but only under constraints that the caller
  /// must know about because they cost accuracy or configuration freedom, e.g.
  /// the FD timeline must contain every monitoring date and the barrier must land
  /// on a node. The engine enforces the constraints itself and throws
  /// SchemeConfigurationError if the supplied configuration contradicts them.
  SupportedWithConstraints,

  /// The engine cannot price this contract. Not "not yet tuned", not "inaccurate"
  /// -- structurally cannot. Calling the engine throws UnsupportedContractError.
  Unsupported
};

/// The answer to "can this engine price this contract", with the reason attached.
///
/// The reason string is not decoration: it is the message that ends up in the
/// UnsupportedContractError and, in Phase 6, in the Python exception. A capability
/// query that returns a bare bool forces the caller to guess why.
struct EngineSupport {
  SupportLevel level = SupportLevel::Unsupported;

  /// Empty when level == Supported. Otherwise a specific sentence naming the
  /// structural feature responsible, e.g. "discrete monitoring schedule forces
  /// the time grid to contain every monitoring date".
  std::string reason;
};

/// Number of monitoring dates, or 0 for a non-barrier contract. Convenience for
/// the engines' timeline construction and for diagnostics.
std::uint64_t monitoring_count(const ContractSpec &contract);

/// Human-readable classification names, for diagnostics and Phase 6 __repr__.
std::string to_string(PathDependence dependence);
std::string to_string(TerminalRegularity regularity);
std::string to_string(SupportLevel level);

} // namespace pricecore
