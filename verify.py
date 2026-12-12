"""Finite diagnostics for the regularized product-overlap paper.
Python 3.10+ and NumPy. The Ramsey and limiting arguments are analytical.
"""
import itertools as it
import math
from collections import Counter
import numpy as np

rng = np.random.default_rng(20261212)
cnt = Counter()


def test(key, value, tol=2.e-9):
    if not np.isfinite(value) or value < -tol:
        raise ArithmeticError((key, value))
    cnt[key] += 1


def close(key, value, target=0, tol=2.e-9):
    test(key, -np.linalg.norm(value-target),tol)


def adj(a):
    return a.conj().T


def random_matrix(n, m):
    return rng.standard_normal((n,m))+1j*rng.standard_normal((n,m))


def random_state(n,r):
    x = random_matrix(n,r)
    return (x@adj(x))/np.linalg.norm(x)**2


def orth(n):
    return np.linalg.qr(random_matrix(n,n))[0]


def anti(d):
    s = np.eye(d*d).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)
    return (np.eye(d*d)-s)/2


def regroup(a,b,d,e):
    # Each is a bipartite operator on two equal local spaces, of sizes d or e.
    return np.kron(a,b).reshape(d,d,e,e,d,d,e,e).transpose(
        0,2,1,3,4,6,5,7).reshape((d*e)**2,(d*e)**2)


def check_frame(d):
    # Enumerate all phases and row permutations. Neither lab is conjugated.
    n = d*d
    c = (d-1)/(2*d)
    p = regroup(anti(d),anti(d),d,d)
    roots = np.exp(2j*np.pi*np.arange(3)/3)
    f = np.exp(2j*np.pi*np.outer(np.arange(d),np.arange(d))/d)
    h = np.array(list(it.product(roots,repeat=2*d)))
    moment = np.zeros_like(p,dtype=complex)
    first = np.zeros((n,n),dtype=complex)
    size = 0
    for perm in it.permutations(range(d)):
        z = (f[list(perm)][None,:,:]*h[:,:d,None]*h[:,None,d:]).reshape(-1,n)
        w = np.einsum('ai,aj->aij',z,z).reshape(-1,n*n)
        first += z.T@z.conj()
        moment += w.T@w.conj()
        size += len(z)
    first /= size
    moment *= c/size
    close('first moment',first,np.eye(n))
    close('antisymmetric eigenvalue',moment@p,p)
    test('positive majorant',np.linalg.eigvalsh(moment-p)[0])
    cnt['frame vectors enumerated'] += size
    for r in range(1,d+1):
        for s in range(1,d+1):
            for _ in range(5):
                ra = random_state(d,r)
                rb = random_state(d,s)
                # Work in a simultaneous choice of the physical bases
                # in which the filter in the first lab is diagonal.
                lam,u = np.linalg.eigh(ra)
                x = np.diag(lam)
                y = adj(u)@rb@u
                gram = np.kron(np.kron(x,x),np.kron(y,y))
                close('filtered trace',np.trace(moment@gram),c)
    z0 = np.eye(d).reshape(-1)/math.sqrt(d)
    t = np.kron(z0,z0)
    close('two-copy Bell probability',t@p@t,c)


def character_checks():
    # For each shift, prove uniform multiplicities in the full character sum.
    # On omitting the zero difference the sum changes from zero to -1.
    for d in range(2,121):
        for delta in range(1,d):
            g = math.gcd(d,delta)
            hits = Counter((a*delta)%d for a in range(d))
            if hits != Counter({a:g for a in range(0,d,g)}) or d//g<2:
                raise ArithmeticError((d,delta))
            cnt['exact character sums'] += 1


def vectorization():
    for a,b,r,s in [(2,3,4,2),(4,2,2,3),(3,3,4,5),(5,2,3,3)]:
        for _ in range(40):
            x = random_matrix(a,r)
            y = random_matrix(b,s)
            x /= np.linalg.norm(x)
            y /= np.linalg.norm(y)
            t = random_state(a*b,3)
            L = random_state(r*s,4)
            v = np.einsum('ia,jb->ijab',x,y).reshape(-1)
            left = np.vdot(v,np.kron(t,L)@v)
            mat = np.kron(x,y)
            close('transpose identity',left,np.trace(t@mat@L.T@adj(mat)))
            state = np.outer(v,v.conj()).reshape(a*b,r*s,a*b,r*s)
            reduced = np.einsum('ji,iajb->ab',t,state)
            close('residual pairing',np.trace(L@reduced),left)
            test('residual positivity',np.linalg.eigvalsh(reduced)[0])


def split():
    for d in (2,3):
        for r in range(2,5):
            n = d**r
            for _ in range(12):
                terms = [np.eye(n)/n]
                for rank in range(1,d+1):
                    rho = random_state(d,rank)
                    a = np.array([[1.]])
                    for j in range(r):
                        a = np.kron(a,rho)
                    terms.append(a*(1+rng.random()))
                r0 = sum(terms)
                lam,u = np.linalg.eigh(r0)
                rt = (u*np.sqrt(lam))@adj(u)
                c = random_matrix(n,11)
                x = rt@c/np.linalg.norm(c,ord=2)
                parts = [t@np.linalg.solve(r0,x) for t in terms]
                close('noncommuting reconstruction',sum(parts),x)
                for part,t in zip(parts,terms):
                    test('operator upper bound',np.linalg.eigvalsh(t-part@adj(part))[0])


def antiprob(x,y,d,n):
    z = np.outer(x,y).reshape((d,)*(2*n))
    for i in range(n):
        z = (z-z.swapaxes(i,n+i))/2
    return np.vdot(z,z).real


def product_tests():
    for d,n in [(2,3),(3,3),(4,3),(2,4),(3,4),(2,5),(2,6),(5,2),(4,4)]:
        c = (d-1)/(2*d)
        for _ in range(36):
            x = random_matrix(d**n,1).ravel()
            y = random_matrix(d**n,1).ravel()
            x /= np.linalg.norm(x)
            y /= np.linalg.norm(y)
            test('product upper bound',c**(n/2)-antiprob(x,y,d,n))
        p = np.ones(1)
        for _ in range(n//2):
            p = np.kron(p,orth(d).ravel()/math.sqrt(d))
        x,y = p,p
        if n%2:
            x,y = np.kron(p,np.eye(d)[0]),np.kron(p,np.eye(d)[1])
        close('paired tester',antiprob(x,y,d,n),c**(n//2)/2**(n%2))


if __name__ == '__main__':
    character_checks()
    check_frame(2)
    check_frame(3)
    vectorization()
    split()
    product_tests()
    for key, val in sorted(cnt.items()):
        print(f'{key}: {val}')
    print('All finite checks passed. This is not a formal proof.')
