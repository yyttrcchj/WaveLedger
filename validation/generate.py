from pathlib import Path
import math
for tag in ['16','20']:
    r=int(tag)/10
    s=math.exp(-.5*r*r)
    c=1/math.sqrt(2*(1+s))
    d=1/math.sqrt(2*(1-s))
    Path(__file__).with_name('model'+tag+'.molden').write_text(f"""[Molden Format]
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
    print(tag,8*c*c*(2/math.pi)**1.5*s)
