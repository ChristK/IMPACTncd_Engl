/* IMPACTncdEngland is an implementation of the IMPACTncd framework, developed by Chris
 Kypridemos with contributions from Peter Crowther (Melandra Ltd), Maria
 Guzman-Castillo, Amandine Robert, and Piotr Bandosz.

 Copyright (C) 2018-2026 University of Liverpool, Chris Kypridemos

 IMPACTncdEngland is free software; you can redistribute it and/or modify it under
 the terms of the GNU General Public License as published by the Free Software
 Foundation; either version 3 of the License, or (at your option) any later
 version. This program is distributed in the hope that it will be useful, but
 WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
 details. You should have received a copy of the GNU General Public License
 along with this program; if not, see <http://www.gnu.org/licenses/> or write
 to the Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
 MA 02110-1301 USA. */

#ifndef IMPACTNCD_COUNTER_RNG_H
#define IMPACTNCD_COUNTER_RNG_H 1

// =============================================================================
// COUNTER-BASED SEEDING -- THE ONE IMPLEMENTATION
// -----------------------------------------------------------------------------
// Every random draw the disease engine (IMPACTncd_sim.cpp: simcpp() and
// simcpp_year_based()) takes is addressed by WHO and WHEN -- (pid, year) -- plus
// WHAT is being drawn: which disease, or the competing-cause draw. That is what
// makes the engine order-free: a draw does not depend on how many rows precede
// it, so a scenario and the baseline share every draw the scenario does not
// causally touch (common random numbers).
//
// This header exists because the obvious way to express that is wrong, was used
// at every seeding site of the engine, and produced a defect nothing would have
// caught.
//
// The address arithmetic below (COUNTER_STREAM, the DOM_* domains, u32tou64(),
// splitmix64(), person_year(), both draw_id() overloads and fold()) and the two
// seeding functions are copied VERBATIM from IMPACTncd_Engl2026, where the fix
// was made first (2026-08-21). Bit-for-bit identity is deliberate and is pinned
// by inst/tinytest/test_counter_rng.R, section 5, against golden values taken
// from that model's counter_rng_probe(). Do not "tidy" any of it.
//
// -----------------------------------------------------------------------------
// THE DEFECT (ported here 2026-11-29)
// -----------------------------------------------------------------------------
// The original construction was
//
//     rng->seed(u32tou64(pid, year),        // pcg64 SEED   -- shared by every
//               u32tou64(mc, what));        // pcg64 STREAM -- per draw
//     x = rng();                            // then reseed for the next `what`
//
// with `what` the disease's hashed seed (dsmeta[j].seed) for each disease, and
// the literal 1 for the competing-cause draw rn2. I.e. the draw's identity lived
// in pcg64's STREAM while its seed was held constant. pcg64's stream only sets
// the increment c = 2*stream + 1 of its internal LCG s -> a*s + c (mod 2^128),
// and seeding sets s_0 = (seed + c)*a + c, so draw n (n = 1, 2, ...) is the
// output of the state
//     s_n = a^(n+1)*seed + c*(1 + a + ... + a^(n+1))   (mod 2^128):
// a seed-only term plus a stream-only term that never mix. Two generators
// sharing a seed and differing only in c therefore have states that differ at
// draw n by Delta_n = (c2 - c1)*(1 + a + ... + a^(n+1)). Delta_n is NOT a
// constant (Delta_(n+1) - Delta_n = a^(n+2)*(c2 - c1), never 0: a is odd and
// c2 != c1), but it is the SAME for every seed, so across seeds draw n of the
// two generators is f(x) and f(x + Delta_n) over the same x. (More generally,
// for any two start states, s2_n = r*s1_n + a^n*b mod 2^128 with
// r = c2*c1^-1 and b = s2_0 - r*s1_0.) pcg64's output permutation (xsl_rr:
// the two 64-bit halves xor-ed, then rotated by the top 6 bits) is not a hash
// and does not hide this relation. For structured Delta_n the two draws are
// strongly correlated -- and `u32tou64(mc, k)` for k = 0,1,2,... is as
// structured as it gets: the increments of k and k + 1 differ by exactly
// 2^33, so for any two k the two states share at least their lowest 33 bits
// at every draw.
//
// Measured in THIS model, all deterministic rather than noise:
//
//   emulation of the pre-fix simcpp(): 53 of 1,252 cross-disease pairs of the
//   draws the engine actually uses correlated, e.g. t2dm~andep incidence
//   +0.097, stroke~epilepsy +0.034, asthma~pain mortality -0.068.
//
//   first draw on the 31 disease seeds of inputs/sim_design.yaml, N = 100,000
//   (null sd 0.0032): 21-23 of 465 pairs above 5 sd at each of three
//   (mc, year), worst dm~nonmodelled +0.117, alcpr~ctdra -0.105, t2dm~andep
//   +0.095. Because a stream pair's Delta_n (at each draw n) depends only on
//   the two disease-name hashes, it is the SAME pair with the SAME sign at
//   every mc, every year and every run -- RNG-manufactured co-morbidity that
//   looks entirely plausible.
//
// -----------------------------------------------------------------------------
// THE FIX, AND WHY THE OBVIOUS ALTERNATIVES ARE NOT IT
// -----------------------------------------------------------------------------
// Fold the identity into the SEED and use ONE fixed stream. fold() hashes the
// identity together with the person-year (splitmix64 avalanches), so on the one
// stream two identities' states differ at draw n by
// a^(n+1)*(fold(seed, id2) - fold(seed, id1)) (mod 2^128): an offset that
// changes pseudo-randomly from one person-year to the next instead of being
// shared by all of them. The correlation disappears: on the same 31 disease
// seeds, 0 pairs above 4 sd at each of the three (mc, year), worst |z| ~ 3,
// which is what a maximum over 465 pairs should give.
//
//   NOT a fix: DISCARDING DRAWS after seeding. Burn-in changes Delta_n, so it
//   relocates the bad pairs instead of removing them. In IMPACTncd_Engl2026, at
//   K = 32 identities, one discarded draw gave a clean gap-1 mean while its
//   WORST pair got worse (0.069, 43 sd). Judging this on the gap-1 mean rather
//   than the maximum over all C(K,2) pairs is precisely how one concludes it is
//   fixed.
//
//   NOT a fix: SPREADING THE STREAMS. Passing the identity through splitmix64
//   and using it as the stream only randomises WHICH pairs collide -- measured
//   max |cor| 0.129 at K = 24 (IMPACTncd_Engl2026).
//
//   NOT a fix: SWAPPING THE GENERATOR. The defect is in the addressing, not in
//   pcg64. Every generator's `stream` is its own unmixed side channel, and
//   dqrng gives the word a different meaning for each: for xoshiro/xoroshiro,
//   random_64bit_wrapper<>::set_stream(s) is a jump(s), O(s) jumps, and the
//   stream `u32tou64(mc, k)` is ~2^33 already at k = 2. With the fold applied,
//   pcg64 is clean, so a swap buys nothing.
//
// COST. In IMPACTncd_Engl2026 the fold measured +1.3 ns per draw; the engine
// reseeds once per (pid, year, disease), so this is negligible against the
// per-row disease evaluation.
//
// -----------------------------------------------------------------------------
// USING IT
// -----------------------------------------------------------------------------
// Call seed_counter(g, seed, id) and nothing else. Do NOT call g->seed(a, b)
// directly -- that is the defect, and test_counter_rng.R greps the sources to
// make sure it does not come back.
//
//     ckrng::seed_counter(rng, ckrng::person_year(pid, year),
//                              ckrng::draw_id(ckrng::DOM_DISEASE, mc, dseed));
//     double u = uniform(*rng);
//
// DOMAINS keep different consumers' id spaces disjoint, so a disease seed can
// never coincide with the competing-cause draw's literal 1. That separation is
// explicit and structural rather than a side effect of the identity's value.
//
// COLLISIONS. fold() is a bijection in `seed` for any fixed `id`, so two
// person-years within one consumer can never collide. Across ids it is the
// generic 64-bit birthday problem: at 1e8 draws the chance of any collision is
// ~3e-4, and a collision costs one duplicated uniform, not a systematic bias.
// =============================================================================

// WARNING: AFTER EDITING THIS FILE, REBUILD WITH --preclean.
// R's package build does NOT track header dependencies: `R CMD INSTALL` only
// recompiles a .cpp whose own mtime is newer than its .o, so a change confined
// to this header leaves BOTH translation units that include it
// (IMPACTncd_sim.cpp and counter_rng_probe.cpp) stale and the old behaviour
// installed. Use
//     rm -f src/*.o src/*.so && R CMD INSTALL --preclean <pkg>

#include <cstdint>
#include <mystdint.h>
#include <dqrng_generator.h>

namespace ckrng {

// <cstdint> guarantees std::uint64_t (the global name only in practice); the code below, copied verbatim,
// says uint64_t.
using std::uint64_t;

// One fixed stream for every draw in the model. Its value is arbitrary (any
// 64-bit constant does: pcg64 makes the increment 2*stream + 1, always odd);
// what matters is that it never varies, because a VARYING stream is the defect
// this header exists to prevent.
constexpr uint64_t COUNTER_STREAM = 0xDA3E39CB94B95BDBULL;

// Which consumer a draw belongs to. Distinct, arbitrary, and never reused. The
// numbering is IMPACTncd_Engl2026's, kept identical so that the two models'
// arithmetic stays the same and the golden values cross-check.
//
// WARNING: DOM_DISEASE is ONE seeding per (pid, year, disease), from which the
// engine takes SEVERAL draws in sequence (simcpp() and simcpp_year_based()):
//   1st  the incidence uniform `rn1`, drawn at the head of the disease loop;
//   2nd  the SPELL LENGTH of a stochastically cured (dgns.flag, asthma-like)
//        disease, only on a row where it is drawn: an incident onset
//        (set_incident_duration()) or the initial / age-entry row of a
//        prevalent case (set_prevalent_duration()); no other row takes it;
//   next the DIAGNOSIS uniform (EvalDiagnosis() overwrites rn1 with a fresh
//        draw), the 2nd draw on most rows and the 3rd on a spell-length row;
//   next the MORTALITY uniform (EvalMortality() overwrites rn1 again), the 3rd
//        draw on most rows and the 4th on a spell-length row.
// The consequence is that those draws are POSITIONAL: inserting one in the
// middle shifts every later draw for that disease-year. Add at the end, or give
// the new draw its own domain. test_counter_rng.R checks draw positions 1-3
// across all 31 diseases (counter_rng_probe_seq()).
constexpr uint64_t DOM_DISEASE   = 1ULL;  // engine: incidence/spell/diagnosis/mortality
// ACTIVE in this model: the competing-cause draw rn2 that picks the cause of
// death when more than one disease kills in the same person-year, addressed as
// draw_id(DOM_DEATH, mc, 1). (IMPACTncd_Engl2026 retired it with its legacy
// competing-cause model; here it is in use.)
constexpr uint64_t DOM_DEATH     = 2ULL;
// RESERVED below: used by IMPACTncd_Engl2026, unused in this model. Never reuse
// these numbers for a different purpose.
constexpr uint64_t DOM_SETUP     = 3ULL;  // Engl2026: disease setup (set_init_prvl) sites
constexpr uint64_t DOM_XPS_RANK  = 4ULL;  // Engl2026: the exposure-rank copula
constexpr uint64_t DOM_SCENARIO  = 5ULL;  // Engl2026: scenario hooks
constexpr uint64_t DOM_ACM_DEATH = 6ULL;  // Engl2026: the all-cause (ACM) death draw
constexpr uint64_t DOM_ACM_CAUSE = 7ULL;  // Engl2026: the ACM cause-of-death draw
constexpr uint64_t DOM_SPELL     = 8ULL;  // Engl2026: a time-varying spell law's redraw

// Combine two 32-bit values into one 64-bit word.
inline uint64_t u32tou64(const unsigned int low, const unsigned int high)
{
  return ((static_cast<uint64_t>(high)) << 32) | (static_cast<uint64_t>(low));
}

// splitmix64's finalisation, used purely as a mixer: it is a bijection, so
// distinct inputs stay distinct, and it avalanches -- a one-bit change in the
// input changes about half the output bits. That avalanche is the whole point
// here: pcg64 itself mixes neither its seed nor its increment (both enter its
// state linearly; see THE DEFECT at the top of this header).
inline uint64_t splitmix64(uint64_t z)
{
  z ^= z >> 30; z *= 0xBF58476D1CE4E5B9ULL;
  z ^= z >> 27; z *= 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return z;
}

// WHO and WHEN. The same construction at every call site, so a draw for a
// person-year is addressed identically everywhere -- and the domains above are
// what keep those from colliding.
inline uint64_t person_year(const int pid, const int year)
{
  return u32tou64(static_cast<unsigned int>(pid), static_cast<unsigned int>(year));
}

// WHAT is being drawn. `a` and `b` are the consumer's own identifiers, e.g.
// (mc, disease seed) for the engine, or (mc, 1) for the competing-cause draw.
inline uint64_t draw_id(const uint64_t domain, const int a, const int b)
{
  return u32tou64(static_cast<unsigned int>(a), static_cast<unsigned int>(b))
    ^ splitmix64(domain);
}

// As draw_id(), with a third identifier -- for a consumer with several call
// sites per (mc, id) that must draw independently. No engine call site uses it
// in this model; it is kept so that the arithmetic stays identical to
// IMPACTncd_Engl2026's and counter_rng_probe() keeps the same signature.
//
// c = 0 is EXACTLY the two-argument form (x ^ 0 == x), and that equivalence is
// load-bearing: the disease engine uses the two-argument form, its draws are
// consumed inside simcpp() and never reach R, so counter_rng_probe() tests the
// engine's addressing by passing c = 0. If this stops being an identity, that
// probe silently starts testing something the engine does not do.
//
// c = 0 is not forbidden for a consumer that only ever uses the four-argument
// form -- ids stay distinct for any distinct c -- but DOM_DISEASE must not
// acquire a four-argument call site, or c = 0 would alias the engine's own draw.
inline uint64_t draw_id(const uint64_t domain, const int a, const int b,
                        const int c)
{
  return draw_id(domain, a, b)
    ^ (static_cast<uint64_t>(static_cast<unsigned int>(c)) * 0x9E3779B97F4A7C15ULL);
}

// Everything that addresses a draw, mixed into the single word that becomes the
// generator's SEED. The inner splitmix64 decorrelates ids that differ in only
// a few bits (k and k+1); the outer one spreads the XOR across all 64 bits so
// that neighbouring person-years do not share a low-bit pattern either.
inline uint64_t fold(const uint64_t seed, const uint64_t id)
{
  return splitmix64(seed ^ splitmix64(id));
}

// THE ONLY WAY TO SEED. Everything above exists to make this one call correct.
inline void seed_counter(dqrng::rng64_t& g, const uint64_t seed,
                         const uint64_t id)
{
  g->seed(fold(seed, id), COUNTER_STREAM);
}

// -----------------------------------------------------------------------------
// THE DEFECT, RETAINED DELIBERATELY -- testing only.
// -----------------------------------------------------------------------------
// This is the pre-fix construction: identity in the STREAM, seed shared across
// every draw for a person-year. It is kept so that test_counter_rng.R can
// demonstrate its own thresholds actually FIRE -- a test that only ever sees
// clean numbers cannot distinguish "the fix works" from "the test is measuring
// nothing".
//
// WARNING: NEVER call this outside a test. test_counter_rng.R greps the sources
// to make sure the only caller is counter_rng_probe_legacy() in
// counter_rng_probe.cpp.
inline void seed_counter_legacy(dqrng::rng64_t& g, const uint64_t seed,
                                const uint64_t id)
{
  g->seed(seed, id);
}

} // namespace ckrng

#endif // IMPACTNCD_COUNTER_RNG_H
