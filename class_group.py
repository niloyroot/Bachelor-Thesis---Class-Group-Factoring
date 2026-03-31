#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jan 23 13:52:14 2026

@author: niloyroot
"""

def bezout(x,y):
    # extended euclid's algorithm
    # consider binary euclidean method
    (a,b,g,u,v,w) = (1,0,x,0,1,y)
    while(w != 0):
        q = g//w
        (a,b,g,u,v,w) = (u,v,w,a-(q*u),b-(q*v),g-(q*w))
    
    if g < 0:
        a, b, g = -a, -b, -g
        
    return (a,b,g)
        

def neg_reduction(A,B,C):
    # negative discriminant => B^2 - 4AC < 0, and A > 0
    # reduced form ---> (-A < B <= A < C) or (0 <= B <= A = C)
    while(A > C or B > A or B <= -A):
        if A > C:
            (A,B,C) = (C,-B,A)
            
        if A <= C and (B > A or B <= -A):
            b = B%(2*A)
            if b > A:
                b-=(2*A)
            c = (B*B - 4*A*C - b*b)//(-4*A)
            
            (A,B,C) = (A,b,c)
    
    if (A==C and -A < B and B < 0):
        (A,B,C) = (A,-B,C)
    
    return (A,B,C)

def composition(f, g):
    #the two forms have the same discriminant which is < 0, and a > 0
    #returns the reduced composition of the two forms
    a1 = f[0]
    b1 = f[1]
    c1 = f[2]
    a2 = g[0]
    b2 = g[1]
    c2 = g[2]
    
    (U,V,h) = bezout(a1, a2)
    (U2,V2,g) = bezout(h, (b1+b2)//2)
    
    # g = U2(h) + V2(((b1+b2)//2)) = U2(U*a1 + V*a2) + V2(((b1+b2)//2))
    
    (u, v, w) = (U2*U, U2*V, V2)
    
    a3 = (a1*a2)//(g*g)
    b3 = b2 + 2*(a2//g)*(v*((b1-b2)//2) - c2*w)
    D = b1*b1 - 4*a1*c1
    c3 = (b3*b3 - D)//(4*a3)
    
    return neg_reduction(a3, b3, c3)

import math
from factoring import fast_pow, sieve, is_prime, legendre_jacobi, gcd, trial_division
import random

def tonelli(a,p):
     # assume the legendre symbol (a/p) = 1
     a = a%p
     if p%8 == 3 or p%8 == 7:
         x = fast_pow(a, (p+1)//4, p)
         return x
     if p%8 == 5:
         x = fast_pow(a, (p+3)//8, p)
         c = (x*x)%p
         if (c-a)%p != 0:
             x = (fast_pow(2, (p-1)//4, p)*x)%p
         return x
     
     d = random.randint(2, p-1)
     while legendre_jacobi(d, p) != -1:
         d = random.randint(2, p-1)
     
     t = p-1
     s = 0
     while(t%2 == 0):
         t //= 2
         s += 1
     A = fast_pow(a, t, p)
     D = fast_pow(d, t, p)
     m = 0
     powi = 1
     powd = fast_pow(2, s-1)
     
     for i in range(s):
         if (fast_pow(A*fast_pow(D, m, p), powd, p) + 1)%p == 0:
             m += powi
         powi *= 2
         powd //= 2
     
     return (fast_pow(a, (t+1)//2, p)*fast_pow(D, m//2, p))%p
 
def CRT(r, m, n):
    # m is pairwise co-prime
    mu = [1 for i in range(r)]
    c = [1 for i in range(r)]
    
    for i in range(1,r):
        mu[i] = mu[i-1]*m[i-1]
        (a, b, g) = bezout(mu[i], m[i])
        assert(g == 1)
        c[i] = a%(m[i])
    
    M = mu[r-1]*m[r-1]
    nn = n[0]
    for i in range(1,r):
        u = ((n[i] - nn)*c[i])%(m[i])
        nn += u*(mu[i])
    
    nn %= M
    return nn

def rand_form(D):
    # D < 0
    # we are given that D is not 2 or 3 mod 4
    
    while True:
        with open("large_primes.txt", 'r') as f:
            primes = [line.strip() for line in f if line.strip()]
            p = int(random.choice(primes))
        
        a = p
        x = legendre_jacobi(D, a)
        if x == 0 or x == -1: # careful about case x = 0
            continue
        b_a = tonelli(D,a)
        if D%4 == 0:
            b_4 = random.randint(0,1)*2
        else:
            b_4 = 2*random.randint(0,1) + 1
        
        b = CRT(2, [a, 4], [b_a, b_4])
        c = (b*b - D)//(4*a)
        if b*b - 4*a*c != D:
            continue
        
        return neg_reduction(a, b, c)

def fast_comp(f, k):
    if k == 1:
        return f
    
    u = fast_comp(f, k//2)
    if k%2 == 0:
        return composition(u, u)
    else:   
        return composition(composition(u, u), f)
    
def strip_factor(n, p):
    count = 0
    while n % p == 0:
        count += 1
        n //= p
    return count, n

from collections import Counter
    
def schnorr_lenstra(n, s = None, k = None):
    # returns the complete factorization of n using the Schnorr-Lenstra algorithm
    # see below for a test case which has a high chance of leading the algo to run indefinetely
    
    print(f'factoring SL: {n}')
    if is_prime(n) or n==1:
        return {n: 1}
    
    srt = int(math.sqrt(n))
    if srt*srt == n: # if n = p^2, then the only valid ambiguous form is of the form (u, 0, vp^2), uv=s
        sl = schnorr_lenstra(srt) # since otherwise the form will be non-primitive. Hence if f^2 = e, f is invalid.
        return dict(Counter(sl) + Counter(sl))
    
    c = math.sqrt(math.log(n)/math.log(math.log(n)))
    B = math.ceil(math.pow(n,1/(2*c)))
    l = sieve(B)
    p = []
    for b in range(2,B+1):
        if l[b]:
            p.append(b)
    t = len(p)
    
    prod = 1
    
    if k is None:
        k = []
        for i in range(1,t):
            e = (math.log(p[t-1]))//math.log(p[i])
            k.append(fast_pow(p[i], e))
            prod*=(fast_pow(p[i], e))
            
    print(f'c: {c}')
    print(f'B: {B}')
    print(f'k: {prod}')
    
    if s is None:
        s = 1
    
    B2 = 1000000 # random bound on s, could be improved
    l2 = sieve(math.ceil(math.sqrt(B2)))
    sqf = [True for i in range(B2 + 1)]
    for i in range(2,len(l2)):
        if l2[i]:
            j = 1
            while(i*i*j <= B2):
                sqf[i*i*j] = False
                j += 1
                
    while True:
        f = rand_form(-4*n*s)
        print(f'round: {s}, form selected: f={f}')
        g = f
        for p_pow in k:
            g = fast_comp(g, p_pow)
        
        print(f'f^k computed: g={g}')
            
        if g == (1, 0, n*s):
            continue
        
        for i in range(1, math.floor(math.log2(math.sqrt(n))) + 1):
            temp = g
            g = composition(g, g)
            if g == (1, 0, n*s):
                print(f'ambiguous form found: {temp}')
                factor = gcd(temp[0], n)
                if factor == 1:
                    print(f'ambiguous form invalid')
                    break
                sl1 = schnorr_lenstra(factor)
                sl2 = schnorr_lenstra(n//factor)
                ans = Counter(sl1) + Counter(sl2)
                return dict(ans)
        
        s += 1
        while(sqf[s] == False):
            s += 1
    
    return "Fail"

# Schnorr-Lenstra fails for n = 1000250012300171 = p^2 * q, p=100003 and q=100019 primes
# This comes from the fact that h(-4 * p^2 * q * s) = (p - (-4q/p)) * h(-4 * q * s), where (a/m) is the Legendre symbol
# We find that in this case, p+-1 are not B-smooth, so h(-4 * p^2 * q * s) is not B-smooth. So if f is in C(-4sqp^2), 
# it's likely that f^(lcm(1..B)) is not the identity, unless by chance f is selected so that the order of f is B-smooth