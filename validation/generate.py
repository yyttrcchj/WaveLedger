from pathlib import Path
import hashlib
import json
import math
def neutral_model(tag, directory):
    r=int(tag)/10
    s=math.exp(-.5*r*r)
    c=1/math.sqrt(2*(1+s))
    d=1/math.sqrt(2*(1-s))
    destination = Path(directory) / ('model'+tag+'.molden')
    destination.write_text(f"""[Molden Format]
[Title]
Analytic two-centre Gaussian model for software tests
[Atoms] AU
H 1 1 0.0 0.0 -{r/2}
H 2 1 0.0 0.0  {r/2}
[GTO]
1 0
 s 1 1.00
  1.0000000000 1.0000000000

2 0
 s 1 1.00
  1.0000000000 1.0000000000

[MO]
 Sym= A
 Ene= -0.500000
 Spin= Alpha
 Occup= 2.000000
  1 {c:.15f}
  2 {c:.15f}
 Sym= B
 Ene= 0.500000
 Spin= Alpha
 Occup= 0.000000
  1 {d:.15f}
  2 -{d:.15f}
""",newline='\n')
    return destination


def series_models():
    """Two self-generated H3 models with fixed H1-H2 density and different angles."""
    here = Path(__file__).resolve().parent
    r = 1.6
    s = math.exp(-.5*r*r)
    c = 1/math.sqrt(2*(1+s))
    d = 1/math.sqrt(2*(1-s))
    rows = []
    for tag in (90, 120):
        angle = math.radians(tag)
        third = [4*math.sin(angle), 0, r/2-4*math.cos(angle)]
        name = f"series{tag}.molden"
        text = f"""[Molden Format]
[Title]
Analytic H3 angular-series model for software tests
[Atoms] AU
H 1 1 0.0 0.0 -{r/2}
H 2 1 0.0 0.0  {r/2}
H 3 1 {third[0]:.15f} {third[1]:.15f} {third[2]:.15f}
[GTO]
1 0
 s 1 1.00
  1.0000000000 1.0000000000

2 0
 s 1 1.00
  1.0000000000 1.0000000000

3 0
 s 1 1.00
  1.0000000000 1.0000000000

[MO]
 Sym= A
 Ene= -0.500000
 Spin= Alpha
 Occup= 2.000000
  1 {c:.15f}
  2 {c:.15f}
  3 0.000000000000000
 Sym= B
 Ene= 0.500000
 Spin= Alpha
 Occup= 0.000000
  1 {d:.15f}
  2 -{d:.15f}
  3 0.000000000000000
"""
        path = here/name
        path.write_text(text, newline='\n')
        log = here/f"series{tag}.out"
        # Synthetic evidence exercises the parser, not an electronic-structure calculation.
        log.write_text(f"""This is a synthetic parser fixture, not an ORCA calculation.
|  1> ! PBE1PBE def2-TZVP Opt TightSCF
Your calculation utilizes the basis: def2-TZVP
Total Charge           Charge          ....    1
Multiplicity             Mult          ....    1
Number of atoms      ......................    3
CARTESIAN COORDINATES (ANGSTROEM)
------------------------------------
  H      0.0000000000    0.0000000000    {-r/2*0.529177210903:.12f}
  H      0.0000000000    0.0000000000    {r/2*0.529177210903:.12f}
  H      {third[0]*0.529177210903:.12f}    0.0000000000    {third[2]*0.529177210903:.12f}

THE OPTIMIZATION HAS CONVERGED
****ORCA TERMINATED NORMALLY****
""", newline='\n')
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        conversion = here/f"series{tag}.conversion.sha256"
        conversion.write_text(f"{digest}  {name}\n{'0'*64}  synthetic-source.chk\n", newline='\n')
        rows.append(dict(id=f"p{tag}", target=tag, indices=[1, 2, 3], input_sha256=digest,
                         evidence={"upstream_log": hashlib.sha256(log.read_bytes()).hexdigest(),
                                   "conversion": hashlib.sha256(conversion.read_bytes()).hexdigest()}))
    plan = dict(elements=["H", "H", "H"], methods=["aim", "adch", "cm5", "hirshfeld"],
                angle=[1, 2, 3], tolerance=0.1, pairs=[[1, 2]], fragment=[1, 2, 3],
                parameters={"claim_use": "quantitative"}, threads=1,
                binary_sha256="REPLACE_WITH_NATIVE_BINARY_SHA256",
                settings_sha256="66f7870716889bc17ca032ef8f3245deddd5e49d08a356d352211cff3f6ff8b9",
                rows=rows)
    (here/"series-plan-template.json").write_text(json.dumps(plan, indent=2)+"\n")


if __name__ == "__main__":
    for tag in ('16','20'):
        neutral_model(tag, Path(__file__).resolve().parent)
    series_models()
