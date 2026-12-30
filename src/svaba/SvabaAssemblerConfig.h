#pragma once

// ---------------------------------------------------------------------------
// SvabaAssemblerConfig.h
//
// Name of the local-assembly engine, for logging and for contig names
// (c_fermi_<chr>_<start>_<end>_<N>C). svaba assembles with fermi-lite.
// The String Graph Assembler (SGA) that svaba 1.x used, and the
// SVABA_ASSEMBLER_FERMI=0 build that selected it, were removed in Dec 2026.
// ---------------------------------------------------------------------------

#if defined(SVABA_ASSEMBLER_FERMI) && !SVABA_ASSEMBLER_FERMI
#error "SVABA_ASSEMBLER_FERMI=0 (the SGA assembler) is no longer available: svaba assembles with fermi-lite only"
#endif

namespace svaba {
  inline constexpr const char* kAssemblerName = "fermi2";
  inline constexpr const char* kAssemblerTag  = "fermi";
}
