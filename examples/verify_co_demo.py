"""Check a saved run of the three CO examples (no external dependencies)."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def verify(folder, expected_file=None):
    here = Path(__file__).resolve().parent
    load = lambda file: json.loads(file.read_text(encoding="utf-8"))
    ref = load(expected_file or here / "CO.expected.json")
    def require(value, name):
        if not value:
            raise ValueError(f"CO check failed: {name}")
    def close(a, b):
        return math.isclose(a, b, rel_tol=0.0, abs_tol=ref['tolerance_e'])
    digest = hashlib.sha256((here / 'CO.fch').read_bytes()).hexdigest()
    require(digest == ref['input_sha256'], 'distributed CO input')
    for method, reference in ref['charges_e'].items():
        d = load(folder / f'{method}.json')
        require(d['status'] == 'success' and d['analysis'] == method, method)
        require(d['input_sha256'] == digest, method+' input')
        md = d['validation']['metadata']
        require([md['method'], md['basis']] == [ref['method'], ref['basis']], 'calculation method/basis')
        atoms = d['summary']['atoms']
        require([a['element'] for a in atoms] == ref['elements'] and [a['index'] for a in atoms] == [1, 2], 'atom ordering')
        require(all(close(a['charge'], b) for a, b in zip(atoms, reference)), method+' charges')
    panel = load(folder / 'panel.json'); rp = load(folder / 'replay.json')
    require(panel['ok'] and panel['indices'] == [1] and panel['input_sha256'] == digest and panel['opposite_signs'], 'fragment')
    require(close(panel['range_e'], ref['carbon_range_e']), 'carbon charge range')
    require(all(close(panel['charge_e'][m], v[0]) for m, v in ref['charges_e'].items()), 'carbon charges')
    require(rp['ok'] and rp['same_binary'] and rp['analysis'] == 'cm5', 'replay')
    require([c['field'] for c in rp['checks']] == ref['replay_fields'], 'replay fields')
    require(all(c['ok'] and close(c['new'], v) and close(c['old'], v) and close(c['delta'], 0.0)
                for c, v in zip(rp['checks'], ref['charges_e']['cm5'])), 'replay values')
    print('CO input, method, basis, six charges, carbon fragment and two replay fields agree.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='directory containing five JSON result files')
    verify(parser.parse_args().folder)
