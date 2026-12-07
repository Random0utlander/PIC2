#!/usr/bin/env python3
"""
Generate TOPAS parameter files for the Lu-177 small-scale dosimetry task.

  python make_lu177_params.py                      # defaults
  python make_lu177_params.py --nhomo 20000000 --nunit 15000 --seed 7

Outputs (self-contained, run with `topas <file>`):
  Lu177_homogeneous.txt    one volumetric source over the whole 11x14x3 lattice
  Lu177_heterogeneous.txt  one volumetric source per non-zero voxel (parallel world),
                           histories per source proportional to the relative
                           emission probability read from the figure

Edit HETERO below if my transcription of the figure is wrong.
"""
import argparse

# ----------------------------------------------------------------- geometry
NX, NY, NZ = 11, 14, 3          # voxels in X, Y, Z
PIX = 49.5                      # voxel size in X and Y [um]
THK = 10.0                      # slice thickness in Z [um]
SPHERE_RADIUS_MM = 5.0
WORLD_HL_MM = 6.0
NUCLIDE = "GenericIon(71,177)"  # Lu-177

# Relative emission probability per voxel (rows = Y index j, columns = X index i).
# Row 0 is the top row of the figure. The same map applies to all 3 slices.
Z0 = [0] * 11
HETERO = [
    Z0,
    [10, 0, 10, 0, 10, 0, 0, 0, 0, 0, 0],
    Z0,
    [4] * 11,
    Z0,
    [10] * 5 + [4] * 6,
    Z0,
    [4] * 11,
    Z0,
    [10] * 5 + [0] * 6,
    [10] * 5 + [0] * 6,
    [10] * 5 + [0] * 6,
    [10] * 5 + [0] * 6,
    [10] * 5 + [0] * 6,
]
assert len(HETERO) == NY and all(len(r) == NX for r in HETERO)


def common_block(output_file: str, seed: int) -> str:
    hlx = NX * PIX / 2.0
    hly = NY * PIX / 2.0
    hlz = NZ * THK / 2.0
    return f"""\
################################################################################
# Lu-177 small-scale dosimetry  -  common settings
################################################################################

# ---------------------------------------------------------------- run control
i:Ts/NumberOfThreads             = 0          # 0 = use all available cores
i:Ts/Seed                        = {seed}
i:Ts/ShowHistoryCountAtInterval  = 1000000
b:Ts/ShowCPUTime                 = "True"

# -------------------------------------------------------------------- physics
sv:Ph/Default/Modules = 3 "g4em-standard_opt4" "g4decay" "g4radioactivedecay"
b:Ph/ListProcesses = "True"
d:Ph/Default/LowestElectronEnergy = 1.0 keV

# Range cut of 1 um in water is below Geant4's lowest production threshold
# (~990 eV), so production cuts clamp to ~1 keV. Check the cut table printed at
# start-up.
d:Ph/Default/CutForAllParticles   = 0.001 mm

# Atomic relaxation after internal conversion (X-rays / Auger electrons).
# Set to "False" to ignore. AugerCascade is much slower; enable only to test.
b:Ph/Default/Fluorescence  = "True"
b:Ph/Default/Auger         = "True"
b:Ph/Default/AugerCascade  = "False"

# ------------------------------------------------------------------- geometry
# World: vacuum box. The 5 mm radius water sphere inside it plays the role of the
# spherical water "world" of the task (anything leaving the sphere is lost).
s:Ge/World/Material = "G4_Galactic"
d:Ge/World/HLX = {WORLD_HL_MM} mm
d:Ge/World/HLY = {WORLD_HL_MM} mm
d:Ge/World/HLZ = {WORLD_HL_MM} mm

s:Ge/WaterSphere/Type     = "TsSphere"
s:Ge/WaterSphere/Parent   = "World"
s:Ge/WaterSphere/Material = "G4_WATER"
d:Ge/WaterSphere/RMax     = {SPHERE_RADIUS_MM} mm
d:Ge/WaterSphere/TransX   = 0. mm
d:Ge/WaterSphere/TransY   = 0. mm
d:Ge/WaterSphere/TransZ   = 0. mm

# Lattice: 11 x 14 x 3 voxels of 49.5 x 49.5 x 10 um, centred at the origin.
s:Ge/Lattice/Type     = "TsBox"
s:Ge/Lattice/Parent   = "WaterSphere"
s:Ge/Lattice/Material = "G4_WATER"
d:Ge/Lattice/HLX      = {hlx} um
d:Ge/Lattice/HLY      = {hly} um
d:Ge/Lattice/HLZ      = {hlz} um
d:Ge/Lattice/TransX   = 0. um
d:Ge/Lattice/TransY   = 0. um
d:Ge/Lattice/TransZ   = 0. um

# Central slice (10 um thick), divided into 11 x 14 x 1 scoring voxels.
s:Ge/CentralSlice/Type     = "TsBox"
s:Ge/CentralSlice/Parent   = "Lattice"
s:Ge/CentralSlice/Material = "G4_WATER"
d:Ge/CentralSlice/HLX      = {hlx} um
d:Ge/CentralSlice/HLY      = {hly} um
d:Ge/CentralSlice/HLZ      = {THK / 2.0} um
d:Ge/CentralSlice/TransX   = 0. um
d:Ge/CentralSlice/TransY   = 0. um
d:Ge/CentralSlice/TransZ   = 0. um
i:Ge/CentralSlice/XBins    = {NX}
i:Ge/CentralSlice/YBins    = {NY}
i:Ge/CentralSlice/ZBins    = 1

# --------------------------------------------------------------------- scoring
s:Sc/Dose/Quantity                  = "DoseToMedium"
s:Sc/Dose/Component                 = "CentralSlice"
s:Sc/Dose/OutputType                = "CSV"
s:Sc/Dose/OutputFile                = "{output_file}"
s:Sc/Dose/IfOutputFileAlreadyExists = "Overwrite"
b:Sc/Dose/OutputToConsole           = "False"
# Mean = dose per history (= per Lu-177 decay) in Gy. Sum = total dose in Gy.
sv:Sc/Dose/Report = 4 "Sum" "Mean" "Standard_Deviation" "Histories"
"""


def source_geometry_xyz(i: int, j: int, k: int):
    """Voxel centre [um] for column i (X), row j (Y), slice k (Z)."""
    x = -NX * PIX / 2.0 + (i + 0.5) * PIX
    y = -NY * PIX / 2.0 + (j + 0.5) * PIX      # image row index increases with +Y
    z = -NZ * THK / 2.0 + (k + 0.5) * THK
    return x, y, z


def homogeneous(nhomo: int, seed: int) -> str:
    return common_block("results/Lu177_homogeneous_dose", seed) + f"""
################################################################################
# Source: homogeneous. Uniform emission over the whole lattice (all 3 slices),
# i.e. equal probability per voxel and uniform inside each voxel.
################################################################################
s:So/Lu177/Type                       = "Volumetric"
s:So/Lu177/Component                  = "Lattice"
sc:So/Lu177/ActiveMaterial            = "G4_WATER"
s:So/Lu177/BeamParticle               = "{NUCLIDE}"
d:So/Lu177/BeamEnergy                 = 0. MeV     # ion at rest, decays in place
u:So/Lu177/BeamEnergySpread           = 0.
b:So/Lu177/RecursivelyIncludeChildren = "True"     # include CentralSlice
ic:So/Lu177/NumberOfHistoriesInRun    = {nhomo}
"""


def heterogeneous(nunit: int, seed: int) -> str:
    out = [common_block("results/Lu177_heterogeneous_dose", seed)]
    out.append(f"""
################################################################################
# Source: heterogeneous. One volumetric source per non-zero voxel and slice.
# Histories per source = relative emission probability x {nunit}.
# Source voxels live in a parallel world so they do not affect transport.
# Voxel name: V<slice>_<row>_<col>  (row = Y index, col = X index)
################################################################################
s:Ge/SourceGroup/Type              = "Group"
s:Ge/SourceGroup/Parent            = "World"
b:Ge/SourceGroup/IsParallel        = "True"
s:Ge/SourceGroup/ParallelWorldName = "SourceWorld"
""")
    nsrc, total = 0, 0
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                w = HETERO[j][i]
                if w <= 0:
                    continue
                name = f"V{k}_{j:02d}_{i:02d}"
                x, y, z = source_geometry_xyz(i, j, k)
                n = int(w * nunit)
                nsrc += 1
                total += n
                out.append(f"""
s:Ge/{name}/Type     = "TsBox"
s:Ge/{name}/Parent   = "SourceGroup"
s:Ge/{name}/Material = "G4_WATER"
d:Ge/{name}/HLX      = {PIX / 2.0} um
d:Ge/{name}/HLY      = {PIX / 2.0} um
d:Ge/{name}/HLZ      = {THK / 2.0} um
d:Ge/{name}/TransX   = {x} um
d:Ge/{name}/TransY   = {y} um
d:Ge/{name}/TransZ   = {z} um
s:So/{name}/Type                       = "Volumetric"
s:So/{name}/Component                  = "{name}"
sc:So/{name}/ActiveMaterial            = "G4_WATER"
s:So/{name}/BeamParticle               = "{NUCLIDE}"
d:So/{name}/BeamEnergy                 = 0. MeV
u:So/{name}/BeamEnergySpread           = 0.
b:So/{name}/RecursivelyIncludeChildren = "False"
ic:So/{name}/NumberOfHistoriesInRun    = {n}
""")
    out.append(f"\n# {nsrc} sources, {total} total histories (decays)\n")
    return "".join(out), nsrc, total


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nhomo", type=int, default=10_000_000,
                    help="decays for the homogeneous run")
    ap.add_argument("--nunit", type=int, default=8000,
                    help="decays per unit of relative weight (heterogeneous run)")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    with open("src/Lu177_homogeneous.txt", "w") as f:
        f.write(homogeneous(a.nhomo, a.seed))
    text, nsrc, total = heterogeneous(a.nunit, a.seed)
    with open("src/Lu177_heterogeneous.txt", "w") as f:
        f.write(text)
    print(f"homogeneous : 1 source, {a.nhomo} decays")
    print(f"heterogeneous: {nsrc} sources, {total} decays")
