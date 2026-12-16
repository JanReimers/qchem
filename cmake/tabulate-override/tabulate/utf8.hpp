// File: cmake/tabulate-override/tabulate/utf8.hpp  OUR replacement for tabulate's display-width probe (lane G 2026-12-15).
//
// WHY.  The pinned tabulate (b9026bf1, cmake/Dependencies.cmake) measures a multi-byte cell with wcswidth, whose answer depends
// on LC_CTYPE, so it swaps std::locale::global to the cell's locale and back around EVERY cell (glibc has no wcswidth_l).  That
// is process-global state: a table printed while another thread formats text (a GUI back end, a threaded report) races it, and
// the two std::locale constructions a cell were 86-90% of a sub-second H2O HF run (lane S's cost census, 2026-12-05).
//
// WHAT.  The same two functions, measured from the UTF-8 code points alone: no locale is read or set, so a table's bytes no longer
// depend on the environment (SCFTrace.GoldenTracesUnderThePOSIXLocale) and printing one has no side effect.  Width per code
// point, as glibc's C.UTF-8 wcwidth gives it for everything our tables print: 0 for a combining mark or a zero-width format
// character, 2 for an East Asian wide / fullwidth one or an emoji, 1 otherwise (Greek, sub/superscripts, arrows, math, box
// drawing).  A string that is not valid UTF-8, or holds a control character, falls back to tabulate's own fallback (the count of
// non-continuation bytes), as wcswidth's -1 did.
//
// HOW IT IS FOUND.  QCHEM_TABULATE_INCLUDE lists this directory BEFORE tabulate's own include dir, so every
// `#include <tabulate/utf8.hpp>` inside tabulate resolves here.  Dependencies.cmake STOPS configure if the tabulate pin moves:
// re-read the new pin's utf8.hpp (and its callers' use of get_sequence_length) against this file before moving the guard.
#pragma once
#include <algorithm>
#include <cstdint>
#include <string>

#include <cstdlib>
#include <tabulate/termcolor.hpp>

namespace tabulate {

namespace qchem_width {

struct Range { char32_t lo, hi; };

//! Zero-width code points: combining marks and zero-width format characters (sorted, disjoint).
inline constexpr Range kZero[] = {
  {0x0300, 0x036F}, {0x0483, 0x0489}, {0x0591, 0x05BD}, {0x05BF, 0x05BF}, {0x05C1, 0x05C2}, {0x05C4, 0x05C5},
  {0x05C7, 0x05C7}, {0x0610, 0x061A}, {0x064B, 0x065F}, {0x0670, 0x0670}, {0x06D6, 0x06DC}, {0x06DF, 0x06E4},
  {0x0E31, 0x0E31}, {0x0E34, 0x0E3A}, {0x0E47, 0x0E4E}, {0x1AB0, 0x1AFF}, {0x1DC0, 0x1DFF}, {0x200B, 0x200F},
  {0x202A, 0x202E}, {0x2060, 0x2064}, {0x20D0, 0x20FF}, {0xFE00, 0xFE0F}, {0xFE20, 0xFE2F}, {0xFEFF, 0xFEFF},
};
//! Double-width code points: East Asian wide / fullwidth and the emoji blocks (sorted, disjoint).
inline constexpr Range kWide[] = {
  {0x1100, 0x115F}, {0x231A, 0x231B}, {0x2329, 0x232A}, {0x23E9, 0x23EC}, {0x23F0, 0x23F0}, {0x23F3, 0x23F3},
  {0x25FD, 0x25FE}, {0x2614, 0x2615}, {0x2648, 0x2653}, {0x267F, 0x267F}, {0x2693, 0x2693}, {0x26A1, 0x26A1},
  {0x26AA, 0x26AB}, {0x26BD, 0x26BE}, {0x26C4, 0x26C5}, {0x26CE, 0x26CE}, {0x26D4, 0x26D4}, {0x26EA, 0x26EA},
  {0x26F2, 0x26F3}, {0x26F5, 0x26F5}, {0x26FA, 0x26FA}, {0x26FD, 0x26FD}, {0x2705, 0x2705}, {0x270A, 0x270B},
  {0x2728, 0x2728}, {0x274C, 0x274C}, {0x274E, 0x274E}, {0x2753, 0x2755}, {0x2757, 0x2757}, {0x2795, 0x2797},
  {0x27B0, 0x27B0}, {0x27BF, 0x27BF}, {0x2B1B, 0x2B1C}, {0x2B50, 0x2B50}, {0x2B55, 0x2B55}, {0x2E80, 0x303E},
  {0x3041, 0x33FF}, {0x3400, 0x4DBF}, {0x4E00, 0x9FFF}, {0xA000, 0xA4CF}, {0xA960, 0xA97F}, {0xAC00, 0xD7A3},
  {0xF900, 0xFAFF}, {0xFE10, 0xFE19}, {0xFE30, 0xFE6F}, {0xFF00, 0xFF60}, {0xFFE0, 0xFFE6}, {0x16FE0, 0x16FE4},
  {0x17000, 0x18CFF}, {0x1B000, 0x1B2FF}, {0x1F004, 0x1F004}, {0x1F0CF, 0x1F0CF}, {0x1F18E, 0x1F18E},
  {0x1F191, 0x1F19A}, {0x1F200, 0x1F2FF}, {0x1F300, 0x1F64F}, {0x1F680, 0x1F6FF}, {0x1F7E0, 0x1F7EB},
  {0x1F90C, 0x1F9FF}, {0x1FA70, 0x1FAFF}, {0x20000, 0x2FFFD}, {0x30000, 0x3FFFD},
};

template <size_t N> constexpr bool In(char32_t c, const Range (&t)[N]) {
  const Range *r = std::upper_bound(t, t + N, c, [](char32_t v, const Range &x) { return v < x.lo; });
  return r != t && c <= (r - 1)->hi;
}

//! One code point's display width: -1 for a control character (wcwidth's answer), else 0, 1 or 2.
constexpr int Width(char32_t c) {
  if (c == 0) return 0;
  if (c < 0x20 || (c >= 0x7F && c < 0xA0)) return -1;
  if (c < 0x300) return 1;
  if (In(c, kZero)) return 0;
  return In(c, kWide) ? 2 : 1;
}

//! The display width of UTF-8 \a s, or -1 if it is not valid UTF-8 or holds a control character.
inline int DisplayWidth(const std::string &s) {
  int w = 0;
  for (size_t i = 0; i < s.size();) {
    const unsigned char b = static_cast<unsigned char>(s[i]);
    char32_t c;
    size_t n;
    if (b < 0x80)      { c = b;        n = 1; }
    else if (b >= 0xF0 && b < 0xF5) { c = b & 0x07u; n = 4; }
    else if (b >= 0xE0 && b < 0xF0) { c = b & 0x0Fu; n = 3; }
    else if (b >= 0xC2 && b < 0xE0) { c = b & 0x1Fu; n = 2; }
    else return -1;
    if (i + n > s.size()) return -1;
    for (size_t k = 1; k < n; ++k) {
      const unsigned char cb = static_cast<unsigned char>(s[i + k]);
      if ((cb & 0xC0u) != 0x80u) return -1;
      c = (c << 6) | (cb & 0x3Fu);
    }
    const int cw = Width(c);
    if (cw < 0) return -1;
    w += cw;
    i += n;
  }
  return w;
}

} // namespace qchem_width

//! tabulate's entry point, same signature: \a locale is accepted and IGNORED (the width no longer depends on one).
inline size_t get_sequence_length(const std::string &text, const std::string &locale,
                                  bool is_multi_byte_character_support_enabled) {
  (void)locale;
  if (!is_multi_byte_character_support_enabled)
    return text.length();
  const int result = qchem_width::DisplayWidth(text);
  if (result >= 0)
    return static_cast<size_t>(result);
  return (text.length() - std::count_if(text.begin(), text.end(),
                                        [](char c) -> bool { return (c & 0xC0) == 0x80; }));
}

} // namespace tabulate
