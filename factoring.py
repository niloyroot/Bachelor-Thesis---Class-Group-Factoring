def gcd(a,b):
    if b == 0:
        return a
    return gcd(b,a%b)

def sieve(N):
    s = [True for i in range(N + 1)]
    p = 2
    while (p * p <= N):
        if s[p]:
            k = 2
            while (p * k <= N):
                s[p * k] = False
                k += 1
        p += 1
        
    return s

def trial_division(N):
    if N == 1:
        return {1:1}
    l = dict()
    s = sieve(N)
    p = 2
    while(p*p <= N):
        if s[p]==False:
            p+=1
            continue
        c = 0
        while(N%p == 0):
            c+=1
            N//=p
        if c != 0:
            l[p] = c
        p+=1

    if N != 1:
        l[N] = 1

    return l

def fast_pow(x,n,m=None):
    if n == 0:
        return 1
    
    if m is None:
        u = fast_pow(x,n//2)
        if n%2 == 0:
            return u*u
        else:   
            return u*u*x
    else:
        u = fast_pow(x,n//2,m)
        if n%2 == 0:
            return (u*u)%m
        else:
            return (((u*u)%m)*x)%m

def legendre_jacobi(a, m):
    a = a%m
    t = 1
    while (a != 0):
        while (a%2 == 0):
            a = a//2
            if m%8 == 3 or m%8 == 5:
                t = -t
        (a, m) = (m, a)
        if (a%4 == m%4 and a%4 == 3):
            t = -t
        a = a%m
    
    if m == 1:
        return t
    
    return 0

def miller_rabin(n,a):
    t = n-1
    s = 0
    while(t%2==0):
        s+=1
        t//=2
    b = fast_pow(a,t,n)
    if b==1 or b==n-1:
        return True

    for j in range(1,s):
        b = (b*b)%n
        if b==n-1:
            return True

    return False

import random, math

def is_prime(n):
    # deterministic check for n <= 3.3 * 10^24
    if n == 1:
        return False
    bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    primes100 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541]
    
    if n > 3.3*math.pow(10,24):
        bases = primes100[:40]
        
    for p in primes100:
        if n!=p and n%p == 0:
            return False
    for base in bases:
        if n!=base and miller_rabin(n, base) == False:
            return False
    
    return True

def pollard(n,B):
    l1 = sieve(B)
    l = []
    for p in range(2,B+1):
        if l1[p]:
            a = 1
            x = p
            while(x*p <= B):
                a+=1
                x*=p
            l.append((p,a))
    l.reverse()
    c = random.randint(1,n-1)
    m = len(l)
    for i in range(m):
        for j in range(l[i][1]):
            if l[i][0]==2:
                g = gcd(c-1,n)
                if 1<g and g<n:
                    return g
            c = fast_pow(c,l[i][0],n)
    

    return gcd(c-1,n)