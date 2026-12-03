// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cassert>
#include <csignal>
#include <cstdlib>

#ifdef NDEBUG
#error "NDEBUG must be undefined for DELPHI++ test targets"
#endif

extern "C" void delphipp_test_on_sigabrt(int) {
  // CTest WILL_FAIL inverts non-zero exit codes, not uncaught crash signals.
  // Exiting via _Exit(1) from SIGABRT proves assert() fired and called abort().
  std::_Exit(1);
}

int main() {
  std::signal(SIGABRT, delphipp_test_on_sigabrt);
  // Failing-control test registered with WILL_FAIL TRUE to verify that standard
  // assert() remains active and aborts in RelWithDebInfo / Release builds.
  assert(false && "failing-control: active assert must abort");
  return 0;
}
