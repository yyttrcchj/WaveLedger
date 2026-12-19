import json
import shutil
from pathlib import Path

import pytest

from multiwfn_agent.guardrails import inspect_wavefunction, validate_input
from multiwfn_agent.provenance import sha256_file
from multiwfn_agent.runner import _plan


@pytest.fixture
def water(tmp_path):
    src = Path(__file__).resolve().parents[1] / 'validation' / 'water' / 'cc-pvdz-27'
    return Path(shutil.copytree(src, tmp_path / 'case'))


def inspect(d):
    return inspect_wavefunction(d/'water.molden', upstream_log=d/'producer.json', conversion=d/'conversion.sha256')


def mutate(d, changes):
    pf = d/'producer.json'; obj = json.loads(pf.read_text()); obj.update(changes); pf.write_text(json.dumps(obj))


def test_rhf_record(water):
    md = inspect(water)
    assert md['ok'] and md['provenance_status']=='verified' and md['geometry_binding']['status']=='pass'
    assert md['upstream_log']['method_class']=='hartree-fock' and md['electron_count']==20
    assert md['conversion']['source_check']=='matched_local_source'


@pytest.mark.parametrize('changes', [dict(converged=False), dict(converged=1), dict(multiplicity=True),
    dict(electron_count=18), dict(energy_Eh=True), dict(energy_Eh=float('nan')), dict(producer_version=[]),
    dict(method='RKS'), dict(basis=''), dict(checkpoint_sha256='0'*64), dict(molden_sha256='1'*64),
    dict(elements=['Ne','H','H','O','H','H']), dict(coordinates_angstrom=[[0,0,0]]*6)])
def test_invalid_producer(water, changes):
    mutate(water, changes)
    assert not inspect(water)['ok']
    assert not validate_input(water/'water.molden','aim',upstream_log=water/'producer.json',conversion=water/'conversion.sha256')['ok']


@pytest.mark.parametrize('case', ['missing','modified','other_source_type','wrong_export_name','two_sources','occupations'])
def test_rhf_requires_exact_conversion(water,case):
    c=water/'conversion.sha256'; chk=water/'water.chk'; f=water/'water.molden'
    if case=='missing': chk.unlink()
    elif case=='modified': chk.write_bytes(b'changed')
    elif case=='other_source_type': chk.rename(water/'water.gbw'); c.write_text(c.read_text().replace('water.chk','water.gbw'))
    elif case=='wrong_export_name': c.write_text(c.read_text().replace('water.molden','other.molden'))
    elif case=='two_sources': c.write_text(c.read_text()+'0'*64+'  missing.chk\n')
    else:
        old=sha256_file(f); f.write_text(f.read_text().replace('Occup=    2.00000','Occup=    0.00000',1))
        new=sha256_file(f); assert new!=old; c.write_text(c.read_text().replace(old,new)); mutate(water,dict(molden_sha256=new))
    assert not inspect(water)['ok']


def test_requested_nuclear_search():
    assert _plan('aim',{'search_nuclei':True}) == _plan('aim',{})
    with pytest.raises(ValueError,match='endpoint'):
        _plan('aim',{'search_nuclei':False})
