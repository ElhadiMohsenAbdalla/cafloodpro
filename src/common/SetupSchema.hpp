/*

Copyright (c) 2024 Centre for Water Systems,
                   University of Exeter

This file is part of cafloodpro.

cafloodpro is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>
*/

//! \file SetupSchema.hpp
//! Table-driven binding of setup-file keys to Setup members.
//!
//! The historical parser in Setup.cpp is a long if-chain: adding one
//! parameter means writing a dozen lines in the middle of 450. Keys listed
//! in the tables below are bound generically instead, so a new parameter is
//! one struct member plus one table row.
//!
//! Add NEW parameters here, not to the if-chain. Existing keys are left in
//! the if-chain so that no current setup file changes behaviour.
//!
//! \date 2026-11

#ifndef _SETUP_SCHEMA_HPP_
#define _SETUP_SCHEMA_HPP_

#include "Setup.hpp"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace setup_schema {

// ---------------------------------------------------------------------------
// Small helpers (self-contained: no dependency on Utilities.hpp internals)
// ---------------------------------------------------------------------------

inline std::string trim(const std::string& s)
{
    const auto notSpace = [](unsigned char c) { return !std::isspace(c); };
    auto b = std::find_if(s.begin(),  s.end(),  notSpace);
    auto e = std::find_if(s.rbegin(), s.rend(), notSpace).base();
    return (b < e) ? std::string(b, e) : std::string();
}

inline bool iequals(const std::string& a, const std::string& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (std::tolower(static_cast<unsigned char>(a[i])) !=
            std::tolower(static_cast<unsigned char>(b[i]))) return false;
    return true;
}

/// Case-insensitive, whitespace-insensitive key match.
inline bool keyIs(const char* key, const std::string& token)
{
    return iequals(std::string(key), trim(token));
}

inline bool parseValue(const std::string& tok, double& out)
{
    std::istringstream is(trim(tok));
    double v; if (!(is >> v)) return false;
    out = v; return true;
}

inline bool parseValue(const std::string& tok, int& out)
{
    std::istringstream is(trim(tok));
    int v; if (!(is >> v)) return false;
    out = v; return true;
}

inline bool parseValue(const std::string& tok, std::string& out)
{
    out = trim(tok); return true;
}

inline bool parseValue(const std::string& tok, bool& out)
{
    const std::string v = trim(tok);
    if (iequals(v,"true")  || iequals(v,"yes") || v == "1") { out = true;  return true; }
    if (iequals(v,"false") || iequals(v,"no")  || v == "0") { out = false; return true; }
    return false;
}

// ---------------------------------------------------------------------------
// Binding tables
// ---------------------------------------------------------------------------

template<typename T>
struct Binding
{
    const char* key;
    T Setup::*  member;
    const char* help;
};

// -- Real-valued ------------------------------------------------------------
static const Binding<double> kReals[] = {

    // Surface <-> sewer exchange
    {"Coupling Period",        &Setup::swmm_interval,
     "s. Exchange interval. Must be >= the SWMM ROUTING_STEP. "
     "Alias of the historical key 'SWMM Interval'."},

    {"Exchange Deadband",      &Setup::exchange_deadband,
     "m. No exchange below this head difference."},

    {"Max Drain Fraction",     &Setup::max_drain_frac,
     "-. Largest fraction of a cell's stored water removable in one step."},

    {"Max Surcharge Fraction", &Setup::max_surcharge_frac,
     "-. SIGNED only. Largest fraction of the volume stored at the node that "
     "one surface step may return. The coupled nodes have to be storage "
     "units, since a junction reports no volume whatever its head. With "
     "junctions the bound falls back to the inflow of the node and a warning "
     "is written. It keeps the volume of the node positive and is not meant "
     "to damp the oscillation of the exchange."},

    {"Max Release Depth Step", &Setup::max_release_depth_step,
     "m. LEGACY_OVERFLOW only. Largest depth one surface step may add to a "
     "node cell; the rest stays pending. <=0 disables the cap."},
    {"Head Equalisation Factor", &Setup::head_eq_factor,
     "-. Fraction of the volume that levels the two heads that one step may "
     "exchange, in either direction. It is the stability control of the "
     "explicit coupling: 0.5 can at most halve the difference of head, so "
     "the exchange cannot overshoot and change sign. Lower it if the levels "
     "of the nodes still chatter, 0 removes it. With 'Exchange Substepping' "
     "on it also sets the target of the sub-step, and 1.0 is then the "
     "natural value."},

    {"Max Exchange Depth Step", &Setup::max_exchange_depth_step,
     "m. Largest change of depth that one surface step may impose on the "
     "cell of a node through the exchange, in either direction. <=0 removes "
     "it. The exchange does not enter the stability condition of the surface "
     "model directly. It reaches the time step through the depth it leaves "
     "on the cell, which becomes a gradient of the water level, then a "
     "velocity, and the time step follows the largest velocity of the grid. "
     "Bounding the change of depth bounds the velocity that the exchange can "
     "produce. Nothing is kept aside: the difference of head is still there "
     "at the next step, so the volume moves then and the mass is conserved. "
     "The rate it implies is cap*A/dt, which grows as the time step falls, "
     "so it cannot act while the time step is already small."},

    {"Max Exchange Substeps",  &Setup::max_exchange_substeps,
     "-. Largest number of sub-steps that one node may take within one "
     "surface step when 'Exchange Substepping' is on. It is rounded down to "
     "an integer with a minimum of 1. When the bound is reached the head "
     "equalisation limiter bounds the exchange as it does without the "
     "sub-stepping. The report gives how often that happened."},

    // Default node coupling geometry. Per-node overrides go in the
    // 'Node Coupling CSV' table.
    {"Weir Coefficient",          &Setup::cd_default,
     "-. Cd, surface -> sewer."},
    {"Orifice Coefficient",       &Setup::co_default,
     "-. Co, surface -> sewer."},
    {"Weir Coefficient Up",       &Setup::cd_up_default,
     "-. Cd, sewer -> surface."},
    {"Orifice Coefficient Up",    &Setup::co_up_default,
     "-. Co, sewer -> surface."},
    {"Inlet Area",                &Setup::inlet_area_default,
     "m2. Open area of the inlet of a node. 0.0491 m2 is one gully of 250 mm; a node "
     "representing a street reach needs n_gullies x A_gully. <=0 disables "
     "the inlet capacity limit (weir only) -- regression use only."},
    {"Outlet Area",               &Setup::outlet_area_default,
     "m2. Cover opening, sewer -> surface. 0 -> use the manhole area. "
     "<0 disables the limit."},
    {"Manhole Area",              &Setup::manhole_area_default,
     "m2. Manhole plan area."},
    {"Crest Length",              &Setup::crest_length_default,
     "m. Weir crest length. <=0 -> derived from the manhole area."},
};

// -- Boolean ----------------------------------------------------------------
static const Binding<bool> kBools[] = {
    {"Block Drain While Flooding", &Setup::block_drain_flooding,
     "Both modes. A node that SWMM reports as flooding accepts no "
     "surface drainage until the flood volume has been returned."},

    {"Interpolate Node Head", &Setup::interpolate_node_head,
     "Walk the head of the node across the coupling window instead of holding "
     "it at the value of the last update of the sewer model. The sewer model "
     "is advanced once per coupling period while the exchange is evaluated at "
     "every surface step, so a head held still lets the difference of head "
     "change sign inside a window. It costs a lag of one coupling period. Set "
     "it false to hold the head still, as it was before the option "
     "existed."},

    {"Exchange Substepping", &Setup::exchange_substepping,
     "Local time stepping on the exchange. The exchange is a source: it "
     "adds or removes water at the cell of a node without moving water "
     "between neighbouring cells, so it can be advanced on its own sub-step "
     "with no treatment of the faces of the cell. Within one surface step "
     "the exchange is evaluated several times, with the difference of head, "
     "the discharge and both limiters recomputed from the depth of the cell "
     "and from the volume accumulated so far at every sub-step. The number "
     "of sub-steps is chosen for each node so that one sub-step moves at "
     "most the volume that levels the two heads. The exchange itself is a "
     "small part of the run time; what the option is for is to let the "
     "surface model keep a larger slope tolerance and step multiplier. With "
     "it off every node takes one sub-step. It is ignored in "
     "LEGACY_OVERFLOW mode."},

    {"Include WQ", &Setup::include_wq,
     "Enable surface <-> sewer water-quality exchange."},
};

// -- String / filename ------------------------------------------------------
static const Binding<std::string> kStrings[] = {
    {"Node Coupling CSV",  &Setup::node_coupling_file,
     "Per-node coupling overrides. Header row, one row per node. Columns are "
     "optional; omitted columns take the global default."},

    {"WQ Pollutants CSV",  &Setup::wq_pollutants_file,
     "Pollutant table. Header row, one row per species."},
};

// ---------------------------------------------------------------------------
// Enumerated keys
// ---------------------------------------------------------------------------

inline bool bindEnums(const std::vector<std::string>& tokens, Setup& setup)
{
    if (tokens.size() < 2) return false;

    if (keyIs("Exchange Law", tokens[0]))
    {
        const std::string v = trim(tokens[1]);
        if      (iequals(v, "SIGNED"))           setup.exchange_law = ExchangeLaw::SIGNED;
        else if (iequals(v, "LEGACY_OVERFLOW") ||
                 iequals(v, "LEGACY"))           setup.exchange_law = ExchangeLaw::LEGACY_OVERFLOW;
        else
        {
            std::cerr << "Unknown Exchange Law: " << v
                      << " (expected SIGNED or LEGACY_OVERFLOW)" << std::endl;
            return false;
        }
        return true;
    }

    return false;
}

// ---------------------------------------------------------------------------
// Generic binder
// ---------------------------------------------------------------------------

template<typename T, std::size_t N>
inline bool bindTable(const Binding<T> (&table)[N],
                      const std::vector<std::string>& tokens,
                      Setup& setup,
                      bool& parseError)
{
    if (tokens.size() < 2) return false;

    for (const auto& b : table)
    {
        if (!keyIs(b.key, tokens[0])) continue;

        T value{};
        if (!parseValue(tokens[1], value))
        {
            std::cerr << "Could not parse value '" << trim(tokens[1])
                      << "' for element '" << trim(tokens[0]) << "'" << std::endl;
            parseError = true;
            return true;                 // key matched, value did not
        }
        setup.*(b.member) = value;
        return true;
    }
    return false;
}

/// Try every table. Returns true if the key was recognised (whether or not
/// the value parsed; parseError says which).
inline bool bind(const std::vector<std::string>& tokens,
                 Setup& setup,
                 bool& parseError)
{
    if (tokens.empty()) return false;

    return bindTable(kReals,   tokens, setup, parseError)
        || bindTable(kBools,   tokens, setup, parseError)
        || bindTable(kStrings, tokens, setup, parseError)
        || bindEnums(tokens, setup);
}

// ---------------------------------------------------------------------------
// Diagnostics
// ---------------------------------------------------------------------------

/// Levenshtein distance, capped. Used only to suggest a key on a typo.
inline std::size_t editDistance(const std::string& a, const std::string& b)
{
    std::vector<std::size_t> prev(b.size() + 1), cur(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) prev[j] = j;

    for (std::size_t i = 1; i <= a.size(); ++i)
    {
        cur[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j)
        {
            const bool same =
                std::tolower(static_cast<unsigned char>(a[i-1])) ==
                std::tolower(static_cast<unsigned char>(b[j-1]));
            cur[j] = std::min({ prev[j] + 1, cur[j-1] + 1, prev[j-1] + (same ? 0u : 1u) });
        }
        prev = cur;
    }
    return prev[b.size()];
}

inline std::vector<std::string> allKeys()
{
    std::vector<std::string> k;
    for (const auto& b : kReals)   k.push_back(b.key);
    for (const auto& b : kBools)   k.push_back(b.key);
    for (const auto& b : kStrings) k.push_back(b.key);
    k.push_back("Exchange Law");
    return k;
}

/// Print "did you mean ...?" for an unrecognised key, if anything is close.
inline void suggest(const std::string& token)
{
    const std::string t = trim(token);
    std::string best; std::size_t bestD = 5;   // only suggest if reasonably close

    for (const auto& k : allKeys())
    {
        const std::size_t d = editDistance(t, k);
        if (d < bestD) { bestD = d; best = k; }
    }
    if (!best.empty())
        std::cerr << "  did you mean '" << best << "'?" << std::endl;
}

/// Print every schema-bound key with its help text. Called by --info.
inline void printSchema(std::ostream& os)
{
    os << "\nSetup keys bound by schema (defaults apply when omitted):\n";
    for (const auto& b : kReals)   os << "  " << b.key << "\n      " << b.help << "\n";
    for (const auto& b : kBools)   os << "  " << b.key << "\n      " << b.help << "\n";
    for (const auto& b : kStrings) os << "  " << b.key << "\n      " << b.help << "\n";
    os << "  Exchange Law\n      SIGNED | LEGACY_OVERFLOW\n";
}

} // namespace setup_schema

#endif // _SETUP_SCHEMA_HPP_
