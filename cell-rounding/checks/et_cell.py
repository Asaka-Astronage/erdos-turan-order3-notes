"""A rational lower bound for the sixth Fourier moment of the BCC cell.
Python >=3.10. No system data, FFT, trigonometric library or floating point
is used in a proof comparison. See ET.md for the normalization.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial
import sys

# P = {|x_i| <= 2, sum |x_i| <= 3}, volume 32.
# The normalized samples are phi(n)=1/32 int_P cos(pi n.x / 6) dx.
def atan_inv(k, terms=22):
    assert terms % 2 == 0
    lo = sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(terms))
    return lo, lo+Q(1, (2*terms+1)*k**(2*terms+1))

def pi_bounds():
    # Machin: tan(2a)=5/12, tan(4a)=120/119, tan(4a-b)=1.
    u,v=atan_inv(5)
    w,z=atan_inv(239)
    return 16*u-4*z, 16*v-4*w

def mult(n):
    a = (1, 1, 3, 6)[len(set(n))]
    return a << (3-n.count(0))

def make_polynomial(J):
    # The even Taylor truncation of the normalized cosine integral, with
    # pi replaced by pi0. All samples have the same integer denominator.
    pi0=Q(314159265358979323846,10**20)
    lo,hi=pi_bounds()
    assert pi0 < lo < hi < pi0+Q(1,10**20) < Q(22,7)
    a=pi0/6
    num,den=a.numerator,a.denominator
    common=4*factorial(2*J+3)*den**(2*J)
    factors=[(-num*num)**j*den**(2*(J-j))*(factorial(2*J+3)//factorial(2*j+3)) for j in range(J+1)]
    # Integrate the full positive simplex of radius 3 and remove its three
    # caps, each a radius-one simplex translated by 2 e_i. Averaging over
    # all signs keeps exactly the even monomials.
    basis=[]
    for j in range(J+1):
        poly=[]
        for l in range(j+1):
            # even and odd powers of the translation 2e_i in the expansion
            x=comb(2*j+3,2*l)*4**l
            if l: x+=comb(2*j+3,2*l-1)*2**(2*l-1)
            poly.append(x)
        basis.append(poly)
    def integral(n):
        h=[1]+[0]*J
        power=[0]*(J+1)
        for i in n:
            power[0]+=1
            v=1
            for j in range(1,J+1):
                v*=i*i
                h[j]+=i*i*h[j-1]
                power[j]+=v
        ret=0
        for j,fac in enumerate(factors):
            caps=sum(x*power[l]*h[j-l] for l,x in enumerate(basis[j]))
            ret+=fac*(3**(2*j+3)*h[j]-caps)
        return ret
    assert integral((0,0,0))==common
    return integral,common

def floor_decimal(x,k):
    m=10**k
    v=x.numerator*m//x.denominator
    return f'{v//m}.{v%m:0{k}d}'

def certify(M=12,J=40):
    assert M>0 and J>0
    # Taylor through order 2J+1, then Lipschitz in pi.
    error=Q(11*M,7)**(2*J+2)/factorial(2*J+2)+Q(M,2*10**20)
    calc,den=make_polynomial(J)
    scale=10**16
    assert error<Q(1,scale)
    vals=[0]*(M+1)
    weights=[0]*(M+1)
    for n in combinations_with_replacement(range(M+1),3):
        lower=max(0,abs(calc(n))*scale//den-1)
        if n==(0,0,0):lower=scale
        assert 0<=lower<=scale
        vals[max(n)]+=mult(n)*lower**6
        weights[max(n)]+=mult(n)
    assert sum(weights)==(2*M+1)**3
    for m in sorted({v for v in [1,2,3,5,8,M] if v<=M}):
        I=Q(sum(vals[:m+1]),54*scale**6)
        U=162-27*I
        print(f'M={m:2d}  I >= {floor_decimal(I,15)}  162-27I <= {floor_decimal(U+Q(1,10**15),15)}')
    assert I > Q(179667819,10**9)
    assert U < Q(157148969,10**6)
    assert Q(162)-27*Q(11,20)**3==Q(1260063,8000)
    print(f'{sum(weights)} signed frequencies, {comb(M+3,3)} symmetry classes. Taylor degree {2*J}.')
    print('Exact lower certificate for I:',I)
    print('PASS. This certifies a cell integral. The asymptotic transfer is a written argument.')
if __name__=='__main__':
    if not __debug__: sys.exit('Do not use Python -O')
    certify()
