"""Recover the AO density and its intermolecular saddle from each distributed checkpoint.

Optional scientific cross-check requiring PySCF, NumPy, SciPy and h5py. No
WaveLedger or Multiwfn output is read. The output directory must be new.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pyscf
from pyscf import lib, scf
from pyscf.tools import molden
from water_reference import geometry, reference


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(inputs, output):
    lib.num_threads(1)
    output.mkdir(parents=True, exist_ok=False)
    report = []
    for row in json.loads((inputs/'reference.json').read_text())['rows']:
        folder, tag = inputs/row['id'], row['id']
        chk, original = folder/'water.chk', folder/'water.molden'
        producer = json.loads((folder/'producer.json').read_text())
        assert digest(chk) == producer['checkpoint_sha256']
        assert digest(original) == row['molden_sha256'] == producer['molden_sha256']
        mol, data = scf.chkfile.load_scf(str(chk))
        order = row['local_to_canonical']
        expected = [geometry(row['O_O_angstrom'])[i-1] for i in order]
        assert [mol.atom_symbol(i) for i in range(mol.natm)] == [a[0] for a in expected]
        assert np.allclose(mol.atom_coords(unit='Angstrom'), [a[1] for a in expected], atol=1e-9, rtol=0)
        assert mol.basis == producer['basis'] == row['basis'] and mol.nelectron == 20
        mf = scf.RHF(mol)
        dm = mf.make_rdm1(data['mo_coeff'], data['mo_occ'])
        q = float(np.einsum('ij,ji', dm, mf.get_ovlp()))
        energy = float(mf.energy_tot(dm=dm))
        a = reference(mol, dm, row['target_local_pair'])
        b = row['reference']
        diff = dict(electron_count=abs(q-20), total_energy_Eh=abs(energy-row['total_energy_Eh']),
                    position_bohr=math.dist(a['xyz_bohr'], b['xyz_bohr']), rho=abs(a['rho']-b['rho']),
                    laplacian=abs(a['laplacian']-b['laplacian']),
                    eigenvalue=max(abs(x-y) for x,y in zip(a['eigenvalues'], b['eigenvalues'])))
        assert a['endpoints'] == b['endpoints'] and all(math.isfinite(v) and v<1e-8 for v in diff.values()), (tag, diff)
        exported = output/(tag+'.molden')
        molden.from_chkfile(str(exported), str(chk))
        mo, _, coeff, occ, _, _ = molden.load(str(exported), verbose=0)
        # Compare the re-export numerically, allowing formatting to vary with PySCF.
        d2 = scf.RHF(mo).make_rdm1(coeff, occ)
        a2 = reference(mo, d2, row['target_local_pair'])
        re_export_diff = abs(a2['rho']-a['rho'])
        assert re_export_diff < 1e-7 and a2['endpoints'] == a['endpoints']
        report.append(dict(id=tag, differences=diff, reexport_density_difference=re_export_diff,
                           byte_identical_molden=digest(exported)==digest(original)))
    assert len(report)==9
    result = dict(pyscf=pyscf.__version__, rows=report)
    (output/'checkpoint-report.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs',type=Path);parser.add_argument('new_directory',type=Path)
    args=parser.parse_args(); print(json.dumps(check(args.inputs, args.new_directory), indent=2))
