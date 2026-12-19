"""Open fixed-geometry water-dimer RHF calculation and an AO-space BCP reference.

Run with PySCF, NumPy and SciPy. This file neither imports WaveLedger nor reads
Multiwfn output. Lengths in the reference calculation are bohr unless labelled.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pyscf
import scipy
from scipy.optimize import root
from scipy.integrate import solve_ivp
from pyscf import gto, scf, lib
from pyscf.dft import numint
from pyscf.tools import molden


def geometry(separation):
    bond, angle = 0.958, math.radians(104.5)
    u, v = bond * math.cos(angle / 2), bond * math.sin(angle / 2)
    return [('O', (0., 0., 0.)), ('H', (bond, 0., 0.)),
            ('H', (bond * math.cos(angle), bond * math.sin(angle), 0.)),
            ('O', (separation, 0., 0.)), ('H', (separation + u, 0., v)),
            ('H', (separation + u, 0., -v))]


def evaluator(mol, dm):
    def evaluate(r):
        a = numint.eval_ao(mol, np.asarray(r)[None, :], deriv=2)[:, 0, :]
        projected = dm @ a[0]
        dens = a[0] @ projected
        grad = 2 * (a[1:4] @ projected)
        second = 2 * (a[4:10] @ projected)
        xx, xy, xz, yy, yz, zz = second
        hess = 2 * a[1:4] @ dm @ a[1:4].T + np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
        return float(dens), grad, hess
    return evaluate


def reference(mol, dm, local_pair):
    xyz = mol.atom_coords()
    a, b = xyz[local_pair[0]-1], xyz[local_pair[1]-1]
    evaluate = evaluator(mol, dm)
    solution = root(lambda r: evaluate(r)[1], (a+b)/2,
                    jac=lambda r: evaluate(r)[2], tol=1.e-11)
    r = solution.x
    rho, grad, hess = evaluate(r)
    eig, vec = np.linalg.eigh(hess)
    if not solution.success or np.linalg.norm(grad) > 1.e-9 or not eig[1] < -1.e-6 < 0 < 1.e-6 < eig[2]:
        raise ValueError(f'Unresolved nondegenerate (3,-1) critical point: {solution.message}, {eig}')
    # Confirm endpoint identities by integration, without assigning by distance
    # from the saddle. Every nucleus is a possible endpoint on either branch.
    def field(s, r):
        g = evaluate(r)[1]
        return g / max(np.linalg.norm(g), 1.e-15)
    def stop(s, r):
        return np.linalg.norm(xyz-r, axis=1).min() - 0.10
    stop.terminal, stop.direction = True, -1
    ends = []
    for sign in (-1, 1):
        sol = solve_ivp(field, (0., 14.), r + sign * 1.e-3 * vec[:, 2],
                        events=stop, max_step=.08, atol=1.e-9, rtol=1.e-7)
        if sol.status != 1 or len(sol.y_events[0]) != 1:
            raise ValueError('A gradient path did not enter a 0.10-bohr nuclear sphere')
        ends.append(int(np.argmin(np.linalg.norm(xyz-sol.y_events[0][0], axis=1)))+1)
    if sorted(ends) != sorted(local_pair):
        raise ValueError(f'Unexpected reference endpoints {ends}')
    return dict(rho=rho, xyz_bohr=r.tolist(), eigenvalues=eig.tolist(),
                laplacian=float(eig.sum()), gradient_norm=float(np.linalg.norm(grad)),
                endpoints=sorted(ends))


def run(output):
    lib.num_threads(1)
    output.mkdir(parents=True, exist_ok=False)
    cases = [(basis, distance, list(range(1, 7)), False)
             for basis in ('cc-pvdz', 'aug-cc-pvdz') for distance in (2.7, 2.9, 3.2, 3.5)]
    cases.append(('aug-cc-pvdz', 3.2, [4, 6, 5, 1, 3, 2], True))
    rows = []
    for basis, sep, order, permuted in cases:
        tag = basis+'-'+str(round(10*sep))+('-permuted' if permuted else '')
        dest = output/tag; dest.mkdir()
        atoms = geometry(sep)
        mol = gto.M(atom=[atoms[i-1] for i in order], basis=basis, unit='Angstrom',
                    charge=0, spin=0, cart=False, verbose=0)
        mf = scf.RHF(mol); mf.conv_tol = 1.e-12; mf.conv_tol_grad = 1.e-8; mf.max_cycle=100
        checkpoint = dest/'water.chk'
        mf.chkfile = str(checkpoint); energy = mf.kernel()
        if not mf.converged or abs(np.einsum('ij,ji', mf.make_rdm1(), mf.get_ovlp())-20.) > 1.e-8:
            raise ValueError('SCF convergence or electron count failed')
        f = dest/'water.molden'; molden.from_chkfile(str(f), str(checkpoint))
        digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
        producer = dict(schema='waveledger.pyscf-rhf/1', producer_version=pyscf.__version__,
                        method='RHF', basis=basis, converged=bool(mf.converged), energy_Eh=float(energy),
                        charge=mol.charge, multiplicity=mol.spin+1, electron_count=mol.nelectron,
                        elements=[mol.atom_symbol(i) for i in range(mol.natm)],
                        coordinates_angstrom=mol.atom_coords(unit='Angstrom').tolist(),
                        checkpoint_sha256=digest(checkpoint), molden_sha256=digest(f))
        (dest/'producer.json').write_text(json.dumps(producer, indent=2)+'\n', encoding='utf8')
        (dest/'conversion.sha256').write_text(f'{digest(checkpoint)}  water.chk\n{digest(f)}  water.molden\n', encoding='utf8')
        pair = [order.index(k)+1 for k in (2, 4)]
        row = dict(id=tag, basis=basis, O_O_angstrom=sep, local_to_canonical=order,
                   target_local_pair=sorted(pair), total_energy_Eh=float(energy),
                   electron_count=mol.nelectron, reference=reference(mol, mf.make_rdm1(), pair),
                   molden_sha256=hashlib.sha256(f.read_bytes()).hexdigest())
        rows.append(row)
    report = dict(method='restricted Hartree-Fock, fixed nuclei, spherical AOs',
                  pyscf=pyscf.__version__, numpy=np.__version__, scipy=scipy.__version__, rows=rows)
    (output/'reference.json').write_text(json.dumps(report, indent=2)+'\n',encoding='utf8')
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('new_directory',type=Path)
    result=run(p.parse_args().new_directory)
    for row in result['rows']:
        print(row['id'], row['total_energy_Eh'], row['reference']['rho'], row['reference']['endpoints'])
