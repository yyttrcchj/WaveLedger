"""Standalone audit of ordered molecular coordinates (angstrom), no third-party runtime.

Minimize sum of squared residuals over proper rotations with a unit quaternion.
Use only for fixed atom labels. An optimal fit does not prove electronic provenance.
"""
from math import atan2,cos,sin,dist,fsum,isfinite,sqrt


def _largest_eigenvector(a):
    # Symmetric 4x4 Jacobi iteration, with accumulated orthogonal eigenvectors.
    v = [[float(i == j) for j in range(4)] for i in range(4)]
    for _ in range(100):
        p,q = max(((i,j) for i in range(4) for j in range(i+1,4)),
                  key=lambda ij: abs(a[ij[0]][ij[1]]))
        if abs(a[p][q]) <= 1e-15 * max(1e-30, max(abs(a[k][k]) for k in range(4))):
            k = max(range(4),key=lambda i:a[i][i])
            return [row[k] for row in v]
        t = 0.5*atan2(2*a[p][q], a[q][q]-a[p][p])
        c,s = cos(t),sin(t)
        for m in (a,v):
            for row in m:
                row[p],row[q] = c*row[p]-s*row[q],s*row[p]+c*row[q]
        for i in range(4):
            a[p][i],a[q][i] = c*a[p][i]-s*a[q][i],s*a[p][i]+c*a[q][i]
        a[p][q]=a[q][p]=0.
    raise ArithmeticError('rotation solver did not converge')


def indexed_fit(elements_a,xyz_a,elements_b,xyz_b,tol=1e-5):
    n=len(elements_a)
    if not n or list(elements_a)!=list(elements_b):
        return {'status':'fail','reason':'element sequence'}
    if not isfinite(tol) or tol<=0 or any(len(x)!=3*n or not all(map(isfinite,x)) for x in (xyz_a,xyz_b)):
        raise ValueError('invalid coordinates or tolerance')
    def center(x):
        mean=[fsum(x[i::3])/n for i in range(3)]
        return [[x[3*k+i]-mean[i] for i in range(3)] for k in range(n)]
    a,b=center(xyz_a),center(xyz_b)
    (xx,xy,xz),(yx,yy,yz),(zx,zy,zz)=[
        [fsum(u[i]*v[j] for u,v in zip(a,b)) for j in range(3)] for i in range(3)]
    w,x,y,z=_largest_eigenvector([
        [xx+yy+zz,yz-zy,zx-xz,xy-yx],
        [yz-zy,xx-yy-zz,xy+yx,zx+xz],
        [zx-xz,xy+yx,yy-xx-zz,yz+zy],
        [xy-yx,zx+xz,yz+zy,zz-xx-yy]])
    r=[[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],
       [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
       [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]]
    residual=[dist([fsum(i*j for i,j in zip(row,u)) for row in r],v) for u,v in zip(a,b)]
    return dict(status='pass' if max(residual)<=tol else 'fail',mode='indexed_proper_rotation',
                max_deviation_angstrom=max(residual),rmsd_angstrom=sqrt(fsum(t*t for t in residual)/n),
                worst_atom_1based=residual.index(max(residual))+1,tolerance_angstrom=tol,atoms_compared=n)
