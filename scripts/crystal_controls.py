"""Reproduce the basis, counterpoise and timing controls from converged CP2K outputs."""
import json
import re
from statistics import mean, median

from data_checks import ROOT

DATA = ROOT / "convergence/molecular-crystal-controls"
EH_KJMOL = 2625.49963948
S22B = -4.989 * 4.184


def single(path):
    log = path.read_text(errors="replace") if path.exists() else ""
    if "PROGRAM ENDED AT" not in log:
        return None
    if "ABORT" in log or "SCF run NOT converged" in log:
        raise ValueError(f"{path}: SCF failed")
    runs = re.findall(r"SCF run converged in\s+(\d+) steps", log)
    outer = re.findall(r"outer SCF loop converged in\s+\d+ iterations or\s+(\d+) steps", log)
    energy = re.findall(r"(?m)^\s*ENERGY\| Total FORCE_EVAL .*?\[(?:hartree|a\.u\.)\]:?\s+(-?\d+\.\d+)\s*$", log)
    if len(energy) != 1 or not runs or ("outer SCF loop" in log and not outer):
        raise ValueError(f"{path}: expected one converged total energy")
    counts = dict((kind, int(n)) for kind, n in re.findall(
        r"Atomic kind:\s+(\S+)\s+Number of atoms:\s+(\d+)", log))
    result = dict(energy=float(energy[0]), counts=counts,
                  steps=int(outer[-1]) if outer else sum(map(int, runs)))
    for key, pattern in [("d3", r"Dispersion energy:"), ("integral", r"Active atom-composite electrons")]:
        values = re.findall(pattern + r"\s+([-+.\dEe]+)", log)
        if values:
            result[key] = float(values[-1])
    model = re.findall(r"Counterpoise physical centres, all centres, model grid rows\s+(\d+)\s+(\d+)\s+(\d+)", log)
    if model:
        if len(set(model)) != 1:
            raise ValueError(f"{path}: inconsistent fragment grid during SCF")
        result["fragment_grid"] = tuple(map(int, model[-1]))
    for label, pattern in [("electrons", "Number of electrons"),
                           ("orbitals", "Number of orbital functions")]:
        result[label] = int(re.findall(r"(?m)^ " + pattern + r":\s+(\d+)\s*$", log)[-1])
    for key in ["CP2K", "scf_env_do_scf"]:
        entry = re.search(r"(?m)^ " + key + r"\s+1\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s*$", log)
        if entry:
            result[key] = float(entry[1])
    if not counts:
        raise ValueError(f"{path}: no atom counts")
    return result


def require(result, electrons, counts):
    if result["electrons"] != electrons or result["counts"] != counts:
        raise ValueError(f"Unexpected system: {result}")
    return result["energy"]


def crystal_energy(crystal, molecule, formula, electrons, z):
    solid = require(crystal, z*electrons, {el: z*n for el, n in formula.items()})
    gas = require(molecule, electrons, formula)
    if crystal["orbitals"] != z*molecule["orbitals"]:
        raise ValueError("Crystal/monomer basis mismatch")
    return (solid/z - gas) * EH_KJMOL


X23 = {
    "CO2": ({"C": 1, "O": 2}, 16, 4, -29.4),
    "NH3": ({"N": 1, "H": 3}, 8, 4, -38.2),
    "urea": ({"C": 1, "O": 1, "N": 2, "H": 4}, 24, 2, -108.5),
}


def x23_series(cases, archive=False):
    energies = []
    for crystal, (formula, electrons, z, _) in X23.items():
        phases = []
        for phase in ("solid", "molecule"):
            case = cases/crystal/phase if archive else cases/f"{crystal.lower()}-ccgrb-q-{phase}"
            path = case/"output.out"
            r = single(path)
            if r is None:
                raise ValueError(f"{path}: incomplete crystal series")
            basis = "TZV2P-MOLOPT-PBE-GTH" if archive else "ccGRB-Q"
            names = re.findall(r"(?m)^\s*Orbital Basis Set\s+(\S+)\s*$", path.read_text())
            charges = {"C": 4, "H": 1, "N": 5, "O": 6}
            if sorted(names) != sorted(f"{basis}-q{charges[el]}" for el in formula):
                raise ValueError(f"{path}: unexpected orbital bases {names}")
            phases.append(r)
        energies.append(crystal_energy(*phases, formula, electrons, z))
    mae = mean(abs(e-v[3]) for e, v in zip(energies, X23.values()))
    return (*energies, mae)


def check_fragment(g, bare, far=False):
    counts = {"h": 2, "o": 1, "h_ghost": 1} if far else {"h": 2, "o": 1, "h_ghost": 2, "o_ghost": 1}
    require(bare, 10, {"H": 2, "O": 1})
    if (g["electrons"] != 10 or {k.lower(): n for k,n in g["counts"].items()} != counts or
            g.get("fragment_grid", ()) != (3, sum(counts.values()), 3*150*770) or
            abs(g["integral"]-10) > 1e-4 or abs(g["d3"]-bare["d3"]) > 1e-10):
        raise ValueError(f"Incorrect fragment, quadrature or dispersion: {g}")
    delta = (g["energy"]-bare["energy"])*EH_KJMOL
    if far:
        if g["orbitals"] <= bare["orbitals"] or abs(delta) > 0.001:
            raise ValueError(f"Check far-ghost control: {delta:+.6f} kJ/mol")
    elif g["orbitals"] != 2*bare["orbitals"] or delta > 0.01:
        raise ValueError(f"Check borrowed fragment basis or SCF solution: {delta:+.6f} kJ/mol")
    return delta


def assess():
    cases = DATA / "cases"
    baseline = ROOT / "benchmarks/X23-mini/results/validated/gapwxc-gth"
    def run(name):
        result = single(cases / name / "output.out")
        if result is None:
            raise ValueError(f"Missing completed output for {name}")
        return result

    bases = {}
    shifts = {}
    for name, values in (("TZV2P-GTH", x23_series(baseline, archive=True)),
                         ("ccGRB-Q", x23_series(cases))):
        bases[name] = {"energy": dict(zip(X23, values)), "MAE": values[-1],
                       "signed_error": {k: e-X23[k][3] for k, e in zip(X23, values)}}
    for k, (_, _, z, ref) in X23.items():
        ds, dg = [(run(f"{k.lower()}-ccgrb-q-{phase}")["energy"]
                   -single(baseline/k/phase/"output.out")["energy"])*EH_KJMOL
                  for phase in ("solid", "molecule")]
        dl = ds/z - dg
        if abs(dl-(bases["ccGRB-Q"]["energy"][k]-bases["TZV2P-GTH"]["energy"][k])) > 1e-8:
            raise ValueError(f"Inconsistent phase subtraction for {k}")
        shifts[k] = {"DMC": ref, "crystal_per_molecule": ds/z, "gas": dg, "lattice": dl}

    controls = {}
    for basis in ("tz", "qz"):
        s, m = [run(f"co2-{basis}-{phase}") for phase in ("solid", "molecule")]
        controls[basis] = {"lattice": crystal_energy(s, m, *X23["CO2"][:3]), "orbitals_cell": s["orbitals"]}
    seed, warm, cold = [run("co2-qz-"+name) for name in ("pbe-seed", "molecule-from-pbe", "molecule")]
    for x in (seed, warm, cold):
        require(x, 16, {"C": 1, "O": 2})
    controls["QZV3P_gas_atomic_minus_PBE_start"] = (cold["energy"]-warm["energy"])*EH_KJMOL

    dimer = {"S22B": S22B}
    for basis in ("tzvpp", "qzvpp"):
        ab, a, b, ag, bg = [run(f"dimer-{basis}-{k}") for k in ("ab","a","b","a-ghost","b-ghost")]
        e = require(ab, 20, {"H": 4, "O": 2})
        if ab["orbitals"] != a["orbitals"] + b["orbitals"]:
            raise ValueError("Dimer/fragment basis mismatch")
        check_fragment(ag, a)
        check_fragment(bg, b)
        raw = (e-a["energy"]-b["energy"])*EH_KJMOL
        cp = (e-ag["energy"]-bg["energy"])*EH_KJMOL
        dimer[basis] = {"uncorrected": raw, "counterpoise": cp, "correction": cp-raw,
                        "signed_error_uncorrected": raw-S22B, "signed_error_counterpoise": cp-S22B}
    dimer["distant_ghost_change"] = check_fragment(run("dimer-tzvpp-a-far"), run("dimer-tzvpp-a"), far=True)

    ice = {}
    ice_base = ROOT / "benchmarks/DMC-ICE13/basis-controls"
    for name in ("tzvpp","qzvpp","cc-pV5Z"):
        water, ih, vii = [(run(f"ice-{phase}-5z") if name == "cc-pV5Z" else
                           single(ice_base/phase/name/"output.out")) for phase in ("water-ps","Ih","VII")]
        ei, ev = [crystal_energy(r, water, {"H": 2, "O": 1}, 10, 12) for r in (ih,vii)]
        ice[name] = {"Ih": ei, "VII": ev, "VII_minus_Ih": ev-ei, "water_Ha": water["energy"]}
        if name != "cc-pV5Z":
            phases = [single(x)["steps"] for x in ice_base.glob(f"*/{name}/output.out") if x.parent.parent.name != "water-ps"]
            if len(phases) != 13:
                raise ValueError("Incomplete ICE13 series")
            ice[name]["median_crystal_steps"] = median(phases)
    ice["DMC"] = {"Ih": -59.45, "VII": -54.46, "VII_minus_Ih": 4.99}
    lit = json.loads((DATA/"ice-literature.json").read_text())
    if len(set(lit["phases"])) != 13 or lit["phases"][0] != "Ih":
        raise ValueError("Invalid ICE13 population")
    for method, values in lit["DFT"].items():
        errors = [e-r for e, r in zip(values, lit["DMC"], strict=True)]
        if len(errors) != 13:
            raise ValueError("Incomplete literature comparison")
        ice[method] = {"absolute_MAE": mean(map(abs, errors)),
                       "relative_MAE": mean(abs(e-errors[0]) for e in errors[1:])}

    timings = {}
    for name in ("pbe","scan","hse06-ri","skala"):
        a, b = [run(f"timing-{name}-{i}") for i in (1,2)]
        for x in (a,b):
            require(x, 64, {"C":4,"O":8})
        if abs(a["energy"]-b["energy"]) > 1e-6 or a["steps"] != b["steps"]:
            raise ValueError(f"Inconsistent repeat: {name}")
        seconds = [x["CP2K"] for x in (a,b)]
        timings[name] = {"SCF_steps": a["steps"], "wall_seconds": seconds, "mean_wall_seconds": mean(seconds)}
    return {"X23_lattice_kJ_mol": bases, "X23_basis_shifts_kJ_mol": shifts,
            "CO2_extra_controls": controls, "water_dimer_kJ_mol": dimer,
            "ice_kJ_mol_except_water_Ha": ice, "CO2_timings": timings}


if __name__ == "__main__":
    print(json.dumps(assess(), indent=2, allow_nan=False))
