#!/usr/bin/env python3
"""
k-Wall-Sun-Sun prime search.
k-Fibonacci: U_n(k,-1), U_0=0,U_1=1,U_{n+1}=k*U_n+U_{n-1}, D=k^2+4.
k-WSS: p^2 | U_{p-(D/p)}  (D/p Legendre, 0 if p|D), p odd prime.
Matrix exponentiation mod p^2: M=[[k,1],[1,0]], M^n=[[U_{n+1},U_n],[U_n,U_{n-1}]].
"""
import sys, time, math

def sieve(n):
    is_prime = bytearray(b'\x01')*(n+1)
    is_prime[0:2]=b'\x00\x00'
    for i in range(2,int(math.isqrt(n))+1):
        if is_prime[i]:
            is_prime[i*i:n+1:i]=b'\x00'*((n-i*i)//i+1)
    return [i for i,v in enumerate(is_prime) if v]

def legendre(D,p):
    # p odd prime
    if D%p==0:
        return 0
    return 1 if pow(D,(p-1)//2,p)==1 else -1

def U_mod(k,n,mod):
    """U_n(k,-1) mod mod via 2x2 matrix binary exponentiation. n>=0."""
    if n==0:
        return 0
    # M = [[k,1],[1,0]] mod mod
    # res = I, base = M
    # matrices as (a,b,c,d)
    def mul(A,B):
        a1,b1,c1,d1=A; a2,b2,c2,d2=B
        return ((a1*a2+b1*c2)%mod,(a1*b2+b1*d2)%mod,(c1*a2+d1*c2)%mod,(c1*b2+d1*d2)%mod)
    res=(1%mod,0,0,1%mod)
    base=(k%mod,1%mod,1%mod,0)
    e=n
    while e>0:
        if e&1: res=mul(res,base)
        base=mul(base,base)
        e>>=1
    # res = M^n, U_n = res[1] (row0,col1) = b
    return res[1]

def U_mod_fastdoubling(k,n,mod):
    """Independent verification via Lucas fast doubling (U,V,Q^n). Q=-1."""
    # Returns U_n mod mod. Uses (U_n,V_n,Q^n) iterative binary method.
    # Formulas: U_{2m}=U_m*V_m, V_{2m}=V_m^2-2*Q^m, Q^{2m}=(Q^m)^2
    # U_{2m+1}=U_{m+1}^2 - Q*U_m^2, with U_{m+1}=(V_m+P*U_m)/2, P=k, Q=-1
    # V_{2m+1}=V_{m+1}*V_m - P*Q^m, with V_{m+1}=P*U_{m+1}-2*Q*U_m
    # Need modular inverse of 2 mod mod (mod odd? mod=p^2 odd, ok)
    if n==0:
        return 0
    P=k%mod; Q=(-1)%mod
    inv2=pow(2,-1,mod)
    # start with m=0: U0=0,V0=2,Q^0=1
    Um=0; Vm=2%mod; Qm=1%mod
    for bit in bin(n)[2:]:
        # double: (Um,Vm,Qm) -> (U_{2m},V_{2m},Q^{2m})
        U2m=(Um*Vm)%mod
        V2m=(Vm*Vm-2*Qm)%mod
        Q2m=(Qm*Qm)%mod
        if bit=='0':
            Um,Vm,Qm=U2m,V2m,Q2m
        else:
            # need U_{2m+1},V_{2m+1} from (Um,Vm,Qm)
            Um1=((Vm+P*Um)*inv2)%mod  # U_{m+1}
            U2m1=(Um1*Um1 - Q*Um*Um)%mod
            Vm1=(P*Um1-2*Q*Um)%mod  # V_{m+1}
            V2m1=(Vm1*Vm - P*Qm)%mod
            Q2m1=(Q2m*Q)%mod
            Um,Vm,Qm=U2m1,V2m1,Q2m1
    return Um

def main():
    BOUND=int(sys.argv[1]) if len(sys.argv)>1 else 100000
    ks=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else [3,5,6,7,9,10]
    print(f"BOUND={BOUND} ks={ks}",flush=True)
    primes=sieve(BOUND)
    primes=[p for p in primes if p>2]  # odd primes; p=2 trivial cases noted separately
    print(f"{len(primes)} odd primes",flush=True)
    # quick validation: matrix vs fast doubling on small cases
    for k in [1,3,5]:
        for n in [0,1,2,10,100]:
            for mod in [999,999983**2]:
                a=U_mod(k,n,mod); b=U_mod_fastdoubling(k,n,mod)
                assert a==b, f"mismatch k={k} n={n} mod={mod}: {a} vs {b}"
    print("Matrix vs fast-doubling validation passed",flush=True)
    # Known k-WSS to verify: k=2->13, k=3->241, k=5->191 (from literature)
    for (k,p) in [(2,13),(3,241),(5,191)]:
        D=k*k+4; eps=legendre(D,p); n=p-eps
        v=U_mod(k,n,p*p)
        print(f" check k={k} p={p} D={D} eps={eps} n={n} U mod p^2={v} (expect 0)",flush=True)

    for k in ks:
        D=k*k+4
        t0=time.time()
        cands=[]; near=[]
        for idx,p in enumerate(primes):
            eps=legendre(D,p); n=p-eps
            mod=p*p
            v=U_mod(k,n,mod)
            if v==0:
                # verify with fast doubling
                v2=U_mod_fastdoubling(k,n,mod)
                assert v2==0
                cands.append(p)
                print(f"  *** k={k} CANDIDATE p={p} D={D} eps={eps} n={n} ***",flush=True)
            else:
                # near-WSS: v = p*A, A small? v%p should be 0 (law of appearance). Check.
                if v%p!=0:
                    print(f"  WARNING k={k} p={p} v%p={v%p} !=0 (law fails?)",flush=True)
                else:
                    A=v//p
                    # small |A| in signed sense: A<=10 or A>=p-10
                    if A<=10 or A>=p-10:
                        near.append((p,A))
        el=time.time()-t0
        print(f"k={k} D={D}: candidates={cands} near(|A|<=10)={near} time={el:.1f}s",flush=True)

if __name__=="__main__":
    main()
