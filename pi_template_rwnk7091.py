# -*- coding: utf-8 -*-
"""
Created on Thu Nov 28 14:25:52 2019

@author: amtrjs
"""

## Please don't change function names!

import math
from matplotlib import pyplot as plt
import random

########
# Part 1
# 

# Q1a
def pi_gl(n):
    pi_approx = 1
    for i in range(1, n):
        pi_approx += ((-1)**i)*(1/(2*i+1))
    

    return 4*pi_approx


# Q1b
def pi_nik(n):
    pi_approx = 3
    for i in range(1, n):
        pi_approx += 4*((-1)**(i+1))/(2*i*(2*i+1)*(2*i+2))
    return pi_approx


# Q1c
def pi_wallis(n):
    pi_approx = 1
    for i in range(1, n+1):
        pi_approx *= ((2*i)/(2*i -1))*((2*i)/(2*i + 1))
    return 2*pi_approx

# Q1d
pi_gl_error = []
pi_nik_error = []
pi_wallis_error = []
for i in range(1, 500):
    pi_gl_error.append(abs(pi_gl(i)-math.pi))
    pi_nik_error.append(abs(pi_nik(i)-math.pi))
    pi_wallis_error.append(abs(pi_wallis(i)-math.pi))

# plt.semilogy(pi_gl_error, color='red')
# plt.semilogy(pi_nik_error, color='blue')
# plt.semilogy(pi_wallis_error, color='green')
# plt.legend(['pi_gl', 'pi_nik', 'pi_wallis'])
# plt.title('Error in approximations of pi')
# plt.xlabel('n')
# plt.ylabel('Error')
# plt.show() 


# Q1e
# Add answers as comments:
# As n increases the error in the approximations decreases exponentially for all. However pi_nik error decreases at a faster rate. 

########
# Part 2
#

# Q2a 
def pi_euler1(n):
    # getting n primes
    
    primes = []
    num = 3
    while len(primes) < n: # Going until we have n primes
        # Trial division - to see if prime
        for j in range(2, num):
            if num % j == 0:
                break
        # Only triggered if we reach the end of the for loop (without a break). Means is a prime.
        else:
            primes.append(num)
        num += 1 # So we iteratively check the next number until we have n primes.
    
    # Finding the nearest multiple of 4
    denominators = []
    for i in primes:
        denominators.append(4*round(i/4))
    
    # approximating pi
    pi_approx = 1
    for prime, multiple4 in zip(primes, denominators):
        pi_approx *= prime/multiple4
    
    return 4*pi_approx

# print(pi_euler1(10))


# Q2b
def pi_euler2(n):

    pi_approx = 0
    if n == 1:
        pi_approx = 1
    else:
        pi_approx += 1.5
    for i in range(3, n+1):
        # checking to see if i is a prime
        
        for j in range(2, i):
            if i % j == 0:
                break
        # if it is then check if it is a multiple 4m+1.     
        else:
            if ((i-1)/4)%1 == 0:
                i *= -1

        pi_approx += 1/i
    return pi_approx


# print(pi_euler2(10))




# Q2c
pieuler1_error = []
pieuler2_error = []

for i in range(1, 500):
    pieuler1_error.append(abs(pi_euler1(i)-math.pi))
    pieuler2_error.append(abs(pi_euler2(i)-math.pi))

# plt.semilogy(pieuler1_error, color='turquoise')
# plt.semilogy(pieuler2_error, color='black')
# plt.semilogy(pi_gl_error, color='red')
# plt.semilogy(pi_nik_error, color='blue')
# plt.semilogy(pi_wallis_error, color='green')
# plt.legend(['pieuler1', 'pieuler2', 'pi_gl', 'pi_nik', 'pi_wallis'])
# plt.title('Error in approximations of pi')
# plt.xlabel('n')
# plt.ylabel('Error')
# # plt.show()




# Q2d
def montecarlo(M):
    x = []
    y = []
    m_in = 0
    for i in range(M):
        x.append(random.uniform(0, 1))
        y.append(random.uniform(0, 1))
        if x[i]**2 + y[i]**2 <= 1:
            m_in += 1
    return (4*m_in)/M

# print(montecarlo(10))


# Q2e
# (please comment this function out when you've
# completed this part and added your comment
def montecarlo_accuracy(eps):
    M = 100
    pi_approx = montecarlo(M)
    while abs(pi_approx - math.pi) > eps:
        M += 100
        pi_approx = montecarlo(M)
    return pi_approx

# print(montecarlo_accuracy(0.01))


# Add answers as comments
# As M increases our approximation approaches pi, therefore the monte carlo method converges towards pi. The error decreases as M increases.
# It doesnt take many iterations to approximate pi to within 0.01.

##############
# Part 3 below
# Recently two string theorists, Saha and Sinha whilst working on a unifying theory of fundamental forces
# accidently discovered a new formula to approximate pi. 
# What makes this so interested is the fact that lambda can be any value (So long as we converge), 
# therefore we have an infite number of approximation formulas for pi.

def pochhammer(x, i): # doing x*(x+1)*...*(x+n-1)
    result = 1
    for j in range(0, i):
        result *= x+j
    return result

def new_pi_approx(n , lmbda):
    pi_approx = 4
    for i in range(1, n):
        first_term = 1/math.factorial(i)
        second_term = 1/(i+lmbda) - 4/(2*i+1)
        third_term = ((2*i+1)**2)/(4*(i+lmbda)) - i
        
        third_term_pochhammer = pochhammer(third_term, i-1) # As n-1
        
        pi_approx += first_term*second_term*third_term_pochhammer

    return pi_approx

# print(new_pi_approx(10, 3))


new_pi_approx_error = []

for i in range(1, 500):
    new_pi_approx_error.append(abs(new_pi_approx(i, 3)-math.pi))

# Now comparing it to the Gauss-Legendre algorithm
def gauss_legendre_error(n):
    # initial
    pi_approx = []
    a = 1
    b = 1/math.sqrt(2)
    p = 1
    t = 1/4
    for i in range(1, n):
        next_a = (a+b)/2
        b = math.sqrt(a*b)
        t = t - p*((a-next_a)**2)
        a = next_a
        p = 2*p
        pi_approx.append(abs((a+b)**2/(4*t) - math.pi))
    
    return pi_approx

gauss_legendre_error_500 =gauss_legendre_error(500)


plt.semilogy(pieuler1_error, color='turquoise')
plt.semilogy(pieuler2_error, color='black')
plt.semilogy(pi_gl_error, color='red')
plt.semilogy(pi_nik_error, color='blue')
plt.semilogy(pi_wallis_error, color='green')
plt.semilogy(new_pi_approx_error, color='purple')
plt.semilogy(gauss_legendre_error_500, color='orange')
plt.legend(['pieuler1', 'pieuler2', 'pi_gl', 'pi_nik', 'pi_wallis', 'new_pi_approx', 'gauss_legendre_error_500'])
plt.title('Error in approximations of pi')
plt.xlabel('n')
plt.ylabel('Error')
plt.show() 

# From this we can see that gauss legendre algorithm converges to pi in the fewest iterations.
# when compared to the speed of the new_pi_approx algorithm it will be faster as well,
# as with the new method we have to call the pochhammer function, resulting in more computation, rather than the singular 
# for loop in the gauss-legendre, we essentially have 2 in the new approximation.