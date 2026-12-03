// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cassert>

#ifdef NDEBUG
#error "NDEBUG must be undefined for DELPHI++ test targets"
#endif

int main() {
  // Failing-control test registered with WILL_FAIL TRUE to verify that standard
  // assert() remains active and aborts in RelWithDebInfo / Release builds.
  assert(false && "failing-control: active assert must abort");
  return 0;
}
