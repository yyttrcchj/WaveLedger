import pytest
from waveledger.correspondence import track_path_correspondence

def test_collective_symmetry_is_not_a_single_pair_swap():
    f={'elements':['C','C','O','O','H','H'],
       'coordinates':[[1,0,0],[-1,0,0],[0,2,.3],[0,-2,.3],[.5,1,2],[-.5,-1,2]]}
    a=track_path_correspondence([f,f])
    b=track_path_correspondence([f,f],audit_multistart=True,fail_closed=True)
    assert b['status']=='ambiguous' and b['failed_at_frame']==1
    assert b['frames'][1]['margin_angstrom']==pytest.approx(0,abs=1e-10)
    assert b['frames'][1]['indices_1based']==a['frames'][1]['indices_1based']
    assert b['frames'][1]['runner_indices_1based']!=b['frames'][1]['indices_1based']
    assert b['frames'][1]['local_runner_rmsd_angstrom']>0.05

def test_single_element_distinct_sites():
    f={'elements':['O','C','H'], 'coordinates':[[0,0,0],[1,0,0],[1,1,0]]}
    b=track_path_correspondence([f,f],audit_multistart=True)
    assert b['ok'] and b['frames'][1]['runner_indices_1based'] is None
