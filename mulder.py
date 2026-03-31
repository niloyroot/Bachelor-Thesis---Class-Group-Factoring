#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 23 12:38:53 2026

@author: niloyroot
"""

import math
from factoring import fast_pow, sieve, is_prime, legendre_jacobi, gcd, trial_division
import random
from class_group import neg_reduction, composition, rand_form, fast_comp, schnorr_lenstra, strip_factor
from collections import Counter

def mulder(n, b2 = None, s = None, k = None):
    # returns either the complete factorization of n or the square-free decomposition of n
    
    cnt3 = 0 # since we choose r = 3^m, we want to make sure n doesnt contain any powers of 3
    while(n%3==0):
        n//=3
        cnt3+=1
    
    if b2 is None:
        b2 = int(math.pow(n, 1/3))
    
    c = math.sqrt(math.log(b2)/math.log(math.log(b2)))
    B = math.ceil(math.pow(b2,1/(2*c)))
    l = sieve(B)
    p = []
    for b in range(2,B+1):
        if l[b]:
            p.append(b)
    t = len(p)
    k = []
    for i in range(1,t):
        e = (2*math.log(p[t-1]))//math.log(p[i])
        k.append(fast_pow(p[i], e))
    
    s = 1
    
    Bs = 1000000 # random bound on s, could be improved
    l2 = sieve(math.ceil(math.sqrt(Bs)))
    sqf = [True for i in range(Bs + 1)]
    for i in range(2,len(l2)):
        if l2[i]:
            j = 1
            while(i*i*j <= Bs):
                sqf[i*i*j] = False
                j += 1
    
    r = int(fast_pow(3, math.ceil(math.log(math.sqrt(n), 3))))
    l1 = [(3, int(math.ceil(math.log(math.sqrt(n), 3))))]
                
    while True:
        f = rand_form(-4*n*s)
        print(f'round: {s}, form picked: {f}, factoring: {n}')
        g = f
        for p_pow in k:
            g = fast_comp(g, p_pow)
            
        if g == (1, 0, n*s):
            continue
        
        for i in range(1, math.floor(math.log2(math.sqrt(n))) + 1):
            temp = g
            g = composition(g, g)
            if g == (1, 0, n*s):
                factor = gcd(temp[0], n)
                if factor == 1:
                    break
                sl1 = schnorr_lenstra(factor)
                sl2 = schnorr_lenstra(n//factor)
                sl3 = {3:cnt3}
                ans = Counter(sl1) + Counter(sl2) + Counter(sl3)
                return dict(ans)
        
        phi = 1
        for (pp, e) in l1:
            phi*=(fast_pow(pp,e-1)*(pp - legendre_jacobi(-4*n*s, pp)))
         
        
        h = neg_reduction(g[0], g[1]*r, g[2]*r*r)
        l = fast_comp(h, phi)
        a2 = int(math.sqrt(l[0]))
        if a2*a2 == l[0] and n%l[0] == 0 and l[0] != 1:
            b2 = n//(a2*a2)
            b2_fact = schnorr_lenstra(b2, s, k) # we run it for the same s and k
            a_a2 = 1
            for (key, val) in b2_fact.items():
                if val%2 == 0:
                    a_a2*=(fast_pow(key, val//2))
                else:
                    a_a2*=(fast_pow(key, (val-1)//2))
            a = a_a2*a2
            
            a*=fast_pow(3,cnt3//2)
            n*=(3 if cnt3%2==1 else 1)
            return (a, n//(a*a))
        
        s += 1
        while(sqf[s] == False):
            s += 1
    
    return "Fail"