import mpmath as mp
import numpy as np
import cmath
import math
import mpmath
from mpmath import fp
mp.mp.dps = 20  # decimal precision 

import matplotlib
import matplotlib.pyplot as plt
import matplotlib as mpl
from scipy.special import lambertw, wrightomega


mpl.rcParams['axes.linewidth'] = 0.5
plt.rcParams['xtick.labelsize'] = 7
plt.rcParams['ytick.labelsize'] = 7
plt.rcParams['legend.fontsize'] = 'x-small'

#---------------------------------------------------
# Inverse logarithm integral
#---------------------------------------------------

def fast_inv_li_range(N):

    from scipy.special import expi

    #Computes Li^-1(k) for k = 1, 2, ..., N in ~50ms.
    LI_2 = expi(np.log(2.0))
    k = np.arange(1, N + 1, dtype=np.float64)

    # 1. Accurate initial guess using 3-term asymptotic expansion
    x = np.empty_like(k)
    small = k < 6
    x[small] = 2.0 * k[small] + 1.0  # Safe initial values for k = 1..5

    ks = k[~small]
    lnk = np.log(ks)
    lnlnk = np.log(lnk)
    x[~small] = ks * (lnk + lnlnk - 1.0 + (lnlnk - 2.0) / lnk)

    # 2. Vectorized Halley's method (3 iterations guarantees machine precision for all k >= 1)
    for _ in range(3):
        lnx = np.log(x)
        diff = (expi(lnx) - LI_2) - k
        x -= (diff * lnx) / (1.0 + 0.5 * diff / x)
    return x


#---------------------------------------------------
# Compute q_values
#---------------------------------------------------

def llambda(k): 
    if k < 2:
        return(1) 
    else:
        return(k * np.log(k))

def beurling_k_log_k(N):

    arr = np.arange(2, N + 2)
    np.random.seed(42)
    beurling_primes = np.zeros(N, dtype=complex)
    beurling_primes = arr * np.log(arr * np.log(arr)) ##  + 0.01 * 1j) 
    beurling_primes = beurling_primes.astype(complex)
    beurling_primes[0] = 2
    return(beurling_primes)

def compute_q_primes(beurling_config): 

    N = beurling_config['N']
    q_function = beurling_config['q_function']
    q_perturb = beurling_config['q_perturb']
    Primes = beurling_config['Primes']
    q_power = beurling_config['q_power']
    q_shift = beurling_config['q_shift']

    if q_function == 'inverse_Li':
        q_values = fast_inv_li_range(N)
        q_values[0] = 2
    elif q_function == 'primes':
        q_values = np.copy(Primes)
    elif q_function == 'k_log_k':
        q_values = beurling_k_log_k(N)
    elif q_function == 'powered_primes':
        q_values = np.copy(Primes)**q_power

    if q_shift:
        q_shift_c = beurling_config['q_shift_c']
        q_shift_a = beurling_config['q_shift_a']
        q_shift_b = beurling_config['q_shift_b']
        q_shift_d = beurling_config['q_shift_d']
        arr = np.arange(2, N + 2)
        arr_shift = q_shift_c * np.cos(q_shift_d * np.pi * arr) * arr**q_shift_a / (np.log(arr))**q_shift_b
        q_values = q_values + arr_shift  

        q_values[0] = 2

    if q_perturb:
        arr = np.arange(2, N + 2)
        arr_perturb = np.cos(k/20) * arr / (np.log(arr))**2
        q_values = q_values + arr_perturb 
        q_values[0] = 2

    q_values = np.array(q_values)
    sort_indices = np.argsort(np.abs(q_values))
    q_values = q_values[sort_indices] 
    beurling_config['q_values'] = q_values 

    return q_values


#---------------------------------------------------
# Get beurling nums, compute zeta_P_s or zeta_Q_s
#---------------------------------------------------

def generate_sorted_beurling(primes, N, power): 

    # This function works even with complex Beurling primes  
    print("\nNumber of Beurling primes being used :", len(primes)) ### rm
    print("Number of Beurling integers requested:", N) ## rm
  
    # Generates chronologically sorted tuples of (val, sign) for Beurling integers <= N.
    # Sign is -1 if the number contains at least one factor of 2, and +1 otherwise.
 
    if primes[0] != 2:
        # raise ValueError("The first Beurling prime must be exactly 2.")
        print("The first Beurling prime must be exactly 2.")
        print("Assuming your eta_Q is eta_Riemann(power*s)")
        beurling_nums = []
        for k in range(1, N+1):
            beurling_nums.append((k**power,(-1)**(k+1)))
        return(beurling_nums)

    # critical check: Ensure your prime library is actually dense enough up to N
    if np.abs(primes[-1]) < N:
        print(f"Warning: The largest available Beurling prime is {primes[-1]:.2f}, but N_terms={N}.")
        exit() 
        
    # Extract and sort the odd primes that are less than or equal to N
    # odd_primes = sorted([p for p in primes[1:] if np.abs(p) <= N]) 
    odd_primes = sorted([p for p in primes[1:] if abs(p) <= N], key=abs)  
    
    # 1. Backtrack to generate all 'odd' Beurling integers (no factors of 2)
    odd_elements = []
    
    def backtrack_odds(index, current_val):
        odd_elements.append(current_val)
        for i in range(index, len(odd_primes)):
            next_val = current_val * odd_primes[i]
            if np.abs(next_val) > N:
                break
            backtrack_odds(i, next_val)
            
    backtrack_odds(0, 1)
    
    # 2. Multiply each odd element by powers of 2 up to N and track the sign
    beurling_nums = []
    for m in odd_elements:
        current_val = m
        k = 0
        while np.abs(current_val) <= N:
            sign = 1 if k == 0 else -1
            beurling_nums.append((current_val, sign))
            current_val *= 2
            k += 1
     
    # Sort chronologically by the actual generated numerical value
    print("Number of Beurling integers generated:", len(beurling_nums))
    return sorted(beurling_nums, key=lambda x: np.abs(x[0]))


def plot_beurling_walk(beurling_nums):  

    sum = 0
    idx = 0
    sum_brownian = 0
    arr_idx = []
    arr_sum = []
    arr_brownian = []
    np.random.seed(42)

    for number in beurling_nums:
        value = number[0]
        sign = number[1]
        sum += sign
        idx += 1
        sum_brownian += np.random.choice([-1, 1])
        arr_idx.append(idx)
        arr_sum.append(sum)
        arr_brownian.append(sum_brownian)

    plt.plot(arr_idx, arr_sum, lw = 0.4, label = 'Dirichlet walk')
    plt.plot(arr_idx, arr_brownian, lw = 0.4, label = 'Random walk')
    plt.legend(loc='best')
    plt.show()
    return


def compute_beurling_dirichlet_series(beurling_nums, s):

    N_terms = len(beurling_nums)
    eta_sum = 0.0 + 0.0j
    counter = 0
    arr_eta_sum = []
    for val, sign in beurling_nums:
        term = cmath.exp(-s * cmath.log(val)) if np.abs(val) > 1 else 1.0 + 0.0j        
        eta_sum += sign * term
        counter += 1
        arr_eta_sum.append(eta_sum)
        if counter == N_terms:
            break
    # Recover Zeta(s) via the exact functional identity: Zeta(s) = Eta(s) / (1 - 2^(1-s))
    denominator = 1.0 - cmath.exp((1.0 - s) * math.log(2.0))
    
    if abs(denominator) < 1e-15:
        zeta_sum = complex('inf')
    else:
        zeta_sum = eta_sum / denominator
    arr_eta_sum = np.array(arr_eta_sum)
    return eta_sum, zeta_sum, arr_eta_sum


#---------------------------------------------------
# Generate p_values
#---------------------------------------------------

def compute_p_primes(beurling_config): 

    q_values = beurling_config['q_values']
    Primes = beurling_config['Primes']
    p_perturb = beurling_config['p_perturb']
    p_function = beurling_config['p_function']
    N = beurling_config['N']

    if p_function == 'primes':
        p_values = np.copy(Primes) 
    elif p_function == 'inverse_Li':
        p_values = fast_inv_li_range(N)
        p_values[0] = 2
    elif p_function == 'k_log_k':
        p_values = beurling_k_log_k(N)
        p_values[0] = 2

    if p_perturb:
        arr = np.arange(5, N + 5)
        arr_perturb = (1 + np.cos(arr/43)) * arr / (np.log(arr))**2
        p_values = p_values + arr_perturb
        p_values[0] = 2
    beurling_config['p_values'] = p_values
    return(p_values)


#---------------------------------------------------
# Compute the products
#---------------------------------------------------

def direct_compute_F(s, q_values, p_values):

    arr_F = []
    arr_k = []
    N = len(q_values)
    prod = 1

    for k in range(N):
        q_k = q_values[k] 
        p_k = p_values[k]
        if q_k == 0:
            num = 1
        else:
            num = 1 - q_k**(-s) 
        if p_k == 0:
            den = 1
        else:
            den = 1 - p_k**(-s)
        prod *= num / den
        arr_F.append(prod)
        arr_k.append(k)
    arr_F = np.array(arr_F)
    return(arr_k, arr_F)


def compute_F_r(s, r, q_values_r, beurling_config): 

    q_values = beurling_config['q_values']
    p_values = beurling_config['p_values']
    q_mu = beurling_config['q_mu']
    q_alpha = beurling_config['q_alpha']
    q_beta = beurling_config['q_beta']
    q_r_boost = beurling_config['q_r_boost']
    theta = beurling_config['theta']
    truncate = beurling_config['truncate']
    arr_M = beurling_config['arr_M']
    mode = beurling_config['mode']

    # beware: adding/substracting delta_k to old_q_k might result in the new_q_k no longer sorted
    # fix this if you want, but this appears to be a non-consequential issue

    prod = 1
    N = len(q_values_r)
    arr_k = []
    arr_F_r = []
    new_q_values_r = []

    def optimal_rotation(a, b):
        if a == 0 or b == 0:
            return 1 + 0j  # Every unit-modulus z is optimal.
        return -(a / abs(a)) * (b / abs(b)).conjugate()

    for k in range(N):

        old_q_k = q_values_r[k] 
        p_k = p_values[k] 
        if mode == 'additive':
            delta_k = q_mu * r**q_r_boost * (k+1)**q_alpha * (np.log(k+1))**q_beta              
            if old_q_k < p_k:
                new_q_k = old_q_k + min(delta_k, p_k - old_q_k) 
            else:
                new_q_k = old_q_k - min(delta_k, old_q_k - p_k)
            """
            if np.abs(old_q_k - p_k) < np.abs(delta_k):
                new_q_k = p_k
            else:
                new_q_k = old_q_k + optimal_rotation(old_q_k - p_k, delta_k) * delta_k
            """
        elif mode == 'multiplicative':
            q_k = q_values[k]   
            omega_r = (1 - theta)**r
            new_q_k = p_k * (q_k/p_k)**omega_r 

        if truncate and k > arr_M[r]:
            new_q_k = old_q_k
        num = 1 - old_q_k**(-s)
        den = 1 - new_q_k**(-s)
        if truncate and arr_M[r-1] + 1 <= k <= arr_M[r]:
                # add correction to factor
                num *= (1 - q_values[k]**(-s))
                den *= (1 - old_q_k**(-s))
        factor = num / den
        prod *= factor
        arr_k.append(k)
        arr_F_r.append(prod) 
        new_q_values_r.append(new_q_k)
    arr_F_r = np.array(arr_F_r)
    return(arr_k, arr_F_r, new_q_values_r)


#---------------------------------------------------
# stats related to product oscillations
#---------------------------------------------------

def get_phi_and_dots(s, zeta_P_s, zeta_Q_s, arr_F_direct, p_values, beurling_config): 

    j = 0
    arr_phi = []
    arr_F_highs = []
    arr_F_closest = []
    arr_F_lows = []
    arr_F_base1 = []
    arr_F_base2 = []

    F_true, arr_F_view = get_F_true(zeta_P_s, zeta_Q_s, arr_F_direct, beurling_config)  
    F_true_show = get_part(F_true, beurling_config['part'])
    arr_F_view_show = get_part(arr_F_view, beurling_config['part'])

    for k in range(2, len(arr_F_view_show)-1):

        if arr_F_view_show[k] > max(arr_F_view_show[k-1], arr_F_view_show[k+1]):
            j += 1
            k_j = k
            # phi = (2*np.pi*j) - s.imag * np.log(k_j*np.log(k_j)) 
            phi = (2*np.pi*j) - s.imag * np.log(llambda(k_j)) 
            j_max = j
            arr_phi.append(phi)

            F_k_high = arr_F_view_show[k]
            arr_F_highs.append((k, F_k_high))
            kval_base1 = k * np.log(k) * np.exp((1/2)*np.pi/s.imag) 
            k_base1 = int(0.5 + float(np.exp(lambertw(kval_base1)).real))
            if k_base1 < len(arr_F_view_show):
                F_k_base1 = arr_F_view_show[k_base1]
                arr_F_base1.append((k_base1, F_k_base1))
            kval_base2 = k * np.log(k) * np.exp((3/2)*np.pi/s.imag) 
            k_base2 = int(0.5 + float(np.exp(lambertw(kval_base2)).real))
            if k_base2 < len(arr_F_view_show):
                F_k_base2 = arr_F_view_show[k_base2]
                arr_F_base2.append((k_base2, F_k_base2))
            kval_low = k * np.log(k) * np.exp((1.0)*np.pi/s.imag)
            k_low = int(0.5 + float(np.exp(lambertw(kval_low)).real))
            if k_low < len(arr_F_view_show):
                F_k_low = arr_F_view_show[k_low]
                arr_F_lows.append((k_low, F_k_low))
            k_old = k

        if (arr_F_view_show[k-1]  < F_true_show < arr_F_view_show[k] or
                 arr_F_view_show[k]  < F_true_show < arr_F_view_show[k-1]):
            F_k_closest = np.sqrt(arr_F_view_show[k-1]*arr_F_view_show[k-1])
            arr_F_closest.append((k - 0.5, F_k_closest))
        
    arr_phi = np.array(arr_phi)
    if len(arr_phi) == 0:
        phi = 0
        print("Warning: F has no oscillations")
    else:
        phi = arr_phi[-1] 

    oscill_data= {
        'phi':phi,
        'arr_F_highs':arr_F_highs,
        'arr_F_base1':arr_F_base1, 
        'arr_F_base2':arr_F_base2, 
        'arr_F_lows':arr_F_lows, 
        'arr_F_closest':arr_F_closest, 
        's':s,
        'F_true':F_true,
    }
    return(oscill_data) 


def get_F_true(zeta_P_s, zeta_Q_s, arr_F_direct, beurling_config):

    part = beurling_config['part']
    view = beurling_config['view']
    if view == 'zeta': 
        arr_F_view = arr_F_direct * zeta_Q_s  
        F_true = zeta_P_s
    elif view == 'F': 
        arr_F_view = arr_F_direct
        F_true = zeta_P_s / zeta_Q_s 
    return(F_true, arr_F_view)


def get_F_peaks(s, zeta_P_s, zeta_Q_s, arr_F_direct, beurling_config):

    part = beurling_config['part']
    F_true, arr_F_view = get_F_true(zeta_P_s, zeta_Q_s, arr_F_direct, beurling_config)  
    p_values = beurling_config['p_values']
    arr_F_view_show = get_part(arr_F_view, part)  
    oscill_data = get_phi_and_dots(s, zeta_P_s, zeta_Q_s, arr_F_direct, p_values, beurling_config)
    arr_F_closest = oscill_data['arr_F_closest']

    if beurling_config['oscillator'] == 'theory':

        arr_F_lows = []
        arr_F_base1 = []
        arr_F_base2 = []
        arr_F_highs = []
        phi = oscill_data['phi']
        for j in range(len(oscill_data['arr_F_highs']) + 1):  
            k_high  = int(0.5 + np.exp(wrightomega((2*np.pi * (0/4) - (phi - 2*np.pi*j)) / s.imag)))
            k_base1 = int(0.5 + np.exp(wrightomega((2*np.pi * (1/4) - (phi - 2*np.pi*j)) / s.imag)))
            k_low   = int(0.5 + np.exp(wrightomega((2*np.pi * (2/4) - (phi - 2*np.pi*j)) / s.imag)))
            k_base2 = int(0.5 + np.exp(wrightomega((2*np.pi * (3/4) - (phi - 2*np.pi*j)) / s.imag)))
            if k_high > 1:
                F_k_high = arr_F_view_show[k_high]
                arr_F_highs.append((k_high, F_k_high))
                if k_base1 < len(arr_F_view_show):
                    F_k_base1 = arr_F_view_show[k_base1]
                    arr_F_base1.append((k_base1, F_k_base1))
                if k_base2 < len(arr_F_view_show):
                    F_k_base2 = arr_F_view_show[k_base2]
                    arr_F_base2.append((k_base2, F_k_base2))
                    best_k = k_base2
                if k_low < len(arr_F_view_show):
                    F_k_low = arr_F_view_show[k_low]
                    arr_F_lows.append((k_low, F_k_low))
        oscill_data['arr_F_base1'] = arr_F_base1 
        oscill_data['arr_F_base2'] = arr_F_base2 
        oscill_data['arr_F_lows'] = arr_F_lows
        oscill_data['arr_F_highs'] = arr_F_highs 

    elif beurling_config['oscillator'] == 'observed':
        arr_F_base2 = oscill_data['arr_F_base2']
        arr_F_base1 = oscill_data['arr_F_base1']

    last_F_base2 = arr_F_base2[-1]
    zeta_green = last_F_base2[1] 
    last_F_base1 = arr_F_base1[-1]
    zeta_orange = last_F_base1[1] 
    if beurling_config['view'] == 'F':
        zeta_green *= zeta_Q_s
        zeta_orange *= zeta_Q_s
    if len(arr_F_closest) > 1:
        last_F_closest = arr_F_closest[-1]
        zeta_black = last_F_closest[1] 
        if beurling_config['view'] == 'F':
            zeta_black *= zeta_Q_s
    else:
        zeta_black = np.inf
    oscill_data.update({'zeta_orange':zeta_orange, 'zeta_green':zeta_green, 
                        'zeta_black':zeta_black, 'F_true':F_true})
    return(oscill_data)      


#---------------------------------------------------
# Show results
#---------------------------------------------------

def get_part(complex, part):

    if part == 'real':
        return complex.real
    elif part == 'imag':
        return complex.imag
    elif part == 'abs': 
        return np.abs(complex)


def plot_companion_curve_r(s, r, arr_F, arr_F_r, arr_F_direct, zeta_Q_s, arr_k, beurling_config):  

   if beurling_config['show_plots']:

       n_iter = beurling_config['n_iter']
       part = beurling_config['part']
       if beurling_config['view'] == 'zeta':
           arr_F_view = arr_F * zeta_Q_s
           arr_F_r_view = arr_F_r * zeta_Q_s
           arr_F_direct_view = arr_F_direct * zeta_Q_s 
       elif beurling_config['view'] == 'F':
           arr_F_view = arr_F 
           arr_F_r_view = arr_F_r 
           arr_F_direct_view = arr_F_direct 
       ratio = r/n_iter
       color = (ratio, 4*ratio*(1-ratio), 1-ratio) 
       if beurling_config['F_plot'] == 'arr_F':
           curve = arr_F_view
       elif beurling_config['F_plot'] == 'arr_F_r':
           curve = arr_F_r_view
       curve_show = get_part(curve, part)
       plt.plot(arr_k, curve_show, lw = 0.4, color = color, zorder=1) 

       if r == n_iter: 
           arr_F_direct_show = get_part(arr_F_direct_view, part)
           plt.plot(arr_k, arr_F_direct_show, lw = 0.8, color = 'black', zorder=2) 
   return 


def get_Beurling_wave(s, phi, N, shift=0, t_0 = 0): 

    arr_F_wave = []
    for k in range(N):
        if k < 5:
            decay = 0
        else:
            ## decay = np.log((k+1)*np.log(k+1))
            decay = np.log(llambda(k+1))
        F_wave_k = np.cos(phi + shift + (s.imag - t_0) * decay) 
        # F_wave_k = np.exp(1j * (phi + shift + (s.imag - t_0) * decay)) 
        arr_F_wave.append(F_wave_k)
    return(arr_F_wave)


def oscill_plot(arr_k, oscill_data, F_true, part, t_0=0): 

    arr_F_base1 = oscill_data['arr_F_base1']
    arr_F_base2 = oscill_data['arr_F_base2']
    arr_F_highs = oscill_data['arr_F_highs']
    arr_F_lows = oscill_data['arr_F_lows']
    arr_F_closest = oscill_data['arr_F_closest']
    phi = oscill_data['phi']
    s = oscill_data['s']
    N = len(arr_k)

    if len(arr_F_highs) > 0 and len(arr_F_lows) > 0:
        last_high = arr_F_highs[-1]
        last_low = arr_F_lows[-1]
        upper = last_high[1]
        lower = last_low[1]
        baseline = (lower + upper) /2
        amplitude = 0.50 * (upper - lower) / 2
    else:
        amplitude = 0

    for k_base1 in range(len(arr_F_base1)):
        k, Z = arr_F_base1[k_base1]
        plt.scatter(k, Z, color = 'orange', zorder=3, s=8)
    for k_base2 in range(len(arr_F_base2)):
        k, Z = arr_F_base2[k_base2]
        plt.scatter(k, Z, color = 'green', zorder=3, s=8)
    for k_high in range(len(arr_F_highs)):
        k, Z = arr_F_highs[k_high]
        plt.scatter(k, Z, color = 'red', zorder=3, s=8)
    for k_low in range(len(arr_F_lows)):
        k, Z = arr_F_lows[k_low]
        plt.scatter(k, Z, color = 'blue', zorder=3, s=8)
    for k_closest in range(len(arr_F_closest)):
        k, Z = arr_F_closest[k_closest]
        plt.scatter(k, Z, color = 'black', s=8)

    arr_F_wave = get_Beurling_wave(s, phi, N, t_0) 
    F_true_show = get_part(F_true, part)
    arr_F_wave = F_true_show + amplitude * np.array(arr_F_wave)
    plt.plot(arr_k, arr_F_wave, color = 'magenta', lw = 0.4)
    plt.axhline(F_true_show, color='black', linestyle='-', lw = 0.4)   
    return(arr_F_wave) 


def fast_chain_convergence_plot(arr_delta, arr_r, beurling_config):

    if beurling_config['show_plots']:

        # evolution of delta = |1-arr_F_r| to assess convergence speed as r increases
        arr_delta = np.array(arr_delta) 
        plt.plot(arr_r, arr_delta.imag, color = 'magenta', lw = 0.4)  
        plt.plot(arr_r, arr_delta.real, color = 'darkgreen', lw = 0.4)  
        plt.plot(arr_r, np.abs(arr_delta), color = 'orange', lw = 0.4)  
        plt.axhline(0, color='red', lw = 0.4)
        if beurling_config['mode'] == 'multiplicative':
            curve_fit = []
            for r in range(1, beurling_config['n_iter'] + 1):
                omega_r = (1 - beurling_config['theta'])**r
                curve_fit.append(omega_r)   
            plt.plot(arr_r, curve_fit, color='black', lw = 0.4)
        plt.show()

    return


def plot_Z_with_red_wave(s, zeta_P_s, p_values, arr_k, beurling_config):

    part = beurling_config['part']
    Z_plot = 'zeta'   # options: 'zeta', '1/zeta'
    N = len(p_values)

    plt.figure(figsize=(8, 4))
    q_values = np.zeros(N)
    zeta_Q_s = 1 # np.ones(N)

    if Z_plot == 'zeta':
        # to plot zeta
        arr_Euler_Z = [1 /  (1 - (p_values[0])**(-s)),]
        for k in range(1, N):
            arr_Euler_Z.append(arr_Euler_Z[k-1] / (1 - (p_values[k])**(-s)))
    elif Z_plot == '1/zeta':
        # to plot 1/zeta 
        zeta_P_s = 1 / zeta_P_s
        arr_Euler_Z = [(1 - (p_values[0])**(-s)),]
        for k in range(1, N):
            arr_Euler_Z.append(arr_Euler_Z[k-1] * (1 - (p_values[k])**(-s)))

    oscill_data_Z = get_F_peaks(s, zeta_P_s, zeta_Q_s, arr_Euler_Z, beurling_config)
    oscill_plot(arr_k, oscill_data_Z, zeta_P_s, part)
    arr_Euler_Z_show = get_part(arr_Euler_Z, part) #
    plt.plot(arr_k, arr_Euler_Z_show, lw = 0.8, color = 'black', zorder=2, label=f'|Z(s,n)| at s={s}') 
    zeta_green = oscill_data_Z['zeta_green']
    zeta_orange = oscill_data_Z['zeta_orange']
    zeta_P_s_show = get_part(zeta_P_s, part)
    min_error = min(abs(zeta_green - zeta_P_s_show), abs(zeta_orange - zeta_P_s_show))
    zeta_map = { 
                 #'zeta_s': get_part(zeta_s, part),
                 'zeta_P_s': zeta_P_s_show,
                 'zeta_black': oscill_data_Z['zeta_black'],
                 'zeta_green': zeta_green,
                 'zeta_orange': zeta_orange,
                 'zeta_mean': np.sqrt(zeta_green * zeta_orange),
                 'min_error': min_error,
                   }
    for field in zeta_map: 
        print("%3s(%-11s): %8.6f" %(part, field, zeta_map[field])) 

    arr_Euler_1Factor = 1 / (1 - p_values**(-s))
    oscill_data_1Factor = get_phi_and_dots(s, zeta_P_s, 1, arr_Euler_1Factor, p_values, beurling_config)
    phi = oscill_data_1Factor['phi']
    arr_Euler_1Factor_wave = get_Beurling_wave(s, phi, N, shift=np.pi/2) 
    zeta_P_s_show = get_part(zeta_P_s, part)
    amplification = 0.05 
    arr_Euler_1Factor_wave = zeta_P_s_show + amplification * np.array(arr_Euler_1Factor_wave)

    plt.plot(arr_k, arr_Euler_1Factor_wave, lw = 0.4, color = 'red', zorder=2) 
    black_dots_red_wave = []
    for k in range(1, len(arr_Euler_1Factor_wave)): 
        if (arr_Euler_1Factor_wave[k-1]  < zeta_P_s_show < arr_Euler_1Factor_wave[k] or
                 arr_Euler_1Factor_wave[k]  < zeta_P_s_show < arr_Euler_1Factor_wave[k-1]):
            F_k_closest = np.sqrt(arr_Euler_1Factor_wave[k-1]*arr_Euler_1Factor_wave[k-1])
            black_dots_red_wave.append((k - 0.5, F_k_closest))
            plt.scatter(k - 0.5, F_k_closest, color='gray', s = 8) 
            plt.axvline(x=k-0.5, color='black', linewidth=0.4)

    plt.legend()
    plt.show()
    print()
    return(oscill_data_Z, oscill_data_1Factor)


def plot_cycle_GOF(s, oscill_data_Z, oscill_data_1Factor):

    # check the quality and match of the cycle length estimates between Z and Z_1Factor
    # call plot_Z_with_red_wave before, to get oscill_data_Z and oscill_data_1Factor 

    lim = np.exp(2*np.pi/s.imag)
    arr_F_highs_Z = oscill_data_Z['arr_F_highs']  
    arr_F_base1_Z = oscill_data_Z['arr_F_base1']  
    arr_F_highs_1Factor = oscill_data_1Factor['arr_F_highs']  

    old_k_j = 1    
    old_Z_j = 1    
    arr_seq_Z = []
    for j in range(0, len(arr_F_highs_Z)):  
        point = arr_F_highs_Z[j]
        k_j = point[0]
        Z_j = point[1]
        arr_seq_Z.append((k_j, k_j/old_k_j))            
        old_k_j = k_j
        old_Z_j = Z_j

    old_k_j = 1
    arr_seq_1Factor = []
    for j in range(0, len(arr_F_highs_1Factor)):  
        point = arr_F_highs_1Factor[j]
        k_j = point[0]
        arr_seq_1Factor.append((k_j, k_j/old_k_j))
        old_k_j = k_j

    min_len = min(len(arr_seq_Z), len(arr_seq_1Factor))
    arr_seq_Z = arr_seq_Z[-min_len:]
    arr_seq_1Factor = arr_seq_1Factor[-min_len:]

    file = open("output.txt", "w", encoding="utf-8")
    arr_j = []
    arr_diff_Z = []
    arr_diff_1Factor = []
    for j in range(5, min_len):
        arr_j.append(j)
        k_j_Z, ratio_Z = arr_seq_Z[j]
        k_j_1Factor, ratio_1Factor = arr_seq_1Factor[j]
        arr_diff_Z.append(ratio_Z)
        arr_diff_1Factor.append(ratio_1Factor)
        file.write(str(k_j_Z) + "\t" + str(ratio_Z) + "\t" + str(k_j_1Factor) + "\t" 
                    + str(ratio_1Factor) + "\t" + str(lim) + "\n")
    file.close()
    plt.plot(arr_j, arr_diff_Z, color = 'red')
    plt.plot(arr_j, arr_diff_1Factor, color = 'green')
    plt.show()


#---------------------------------------------------
# Modify Beurling system to force a zero in its zeta
#---------------------------------------------------


def force_zero(p_values, p_alt_values):  

    # force a zero at s_0 on the Zeta function originiating from p_values Beurling primes 

    # N = int(0.95*len(p_values))
    N = len(p_values)
    s_0 = 0.8 + 20*1j 

    q_alt1_values_hash = {0: 2.0,}
    q_alt2_values_hash = {0: 2.0,}
    q_values = []
    q_values.append(2.0)

    # select sparse change points k where p_values[k] will be modified
    k = 2  
    ccontinue = True
    arr_change_points = []
    np.random.seed(97)
    alpha = 0.75  # Controls perturbation strength (keep < 1.0 so q_k stays close to p_k)
    mult = 0.97

    index = 1
    while ccontinue:
        change_point = k ## int(k * np.log(k))
        if change_point < N:
            p_ref = p_values[change_point]
            arr_q = [p_ref,]
            p_alt_ref = p_alt_values[change_point]
            u = np.random.uniform(0, 1)
            beta = 0
            if k < 10000:   
                # 800 for s_0 be a zero; 10000 for 0.85 + 20 i be a zero
                if u < 1.00:
                    beta = 1.0
            elif k < 20000:
                if u < 0.25:
                    beta = 0.
            arr_q.extend([p_ref - beta*k**alpha, p_ref + beta*k**alpha]) 
            # arr_q.extend([p_ref * (1 - 1/np.log(k)), p_ref * (1 + 1/np.log(k))])  
            # arr_q.extend([p_alt_ref])  

            arr_q = np.array(arr_q)
            arr_Z =  np.abs(1 / (1 - arr_q**(-s_0))) 
            idx = np.argmin(arr_Z)
            q = arr_q[idx]

            u = np.random.uniform(0, 1)
            # 800 to put 0 at s_0; 10000 to put 0 at 0.85 + 20 i 
            if idx != 0 and np.abs(q) > 2: # and u < 0.5:
                q_alt1_values_hash[index] = q
                q_alt2_values_hash[index] = p_ref
                q_values.append(q)
                index += 1
            else:
                q_values.append(p_ref)
            k = k + 1
        else:
            ccontinue = False
   
    q_alt1_values_hash = dict(sorted(q_alt1_values_hash.items(), key=lambda item: item[1]))
    q_values.sort()   ## beware of complex values

### https://deepblue.lib.umich.edu/items/80a3d22b-2022-435e-9bcb-360f281fb998
###########3 https://arxiv.org/abs/2202.01837  Oscillation of the remainder term in the prime number theorem of Beurling, "caused by a given zeta-zero"
## Szilárd Gy. Révész

    M = len(q_alt1_values_hash)
    q_alt1_values = np.zeros(M, dtype=complex)
    q_alt2_values = np.zeros(M, dtype=complex)
    for index in q_alt1_values_hash:
        q_alt1_values[index] = q_alt1_values_hash[index]
        q_alt2_values[index] = q_alt2_values_hash[index]
    q_alt1_values.sort()  # beware of complex values!
    q_alt2_values.sort()  # beware of complex values!

    arr_k_F = list(range(M))
    arr_k_Q = list(range(len(q_values)))
    arr_k_P = list(range(len(p_values)))

    beurling_nums_alt1_Q = generate_sorted_beurling(q_alt1_values, M, beurling_config['p_power'])
    beurling_nums_alt2_Q = generate_sorted_beurling(q_alt2_values, M, beurling_config['p_power'])
    beurling_nums_Q = generate_sorted_beurling(q_values, N, beurling_config['p_power'])

    plot_beurling_walk(beurling_nums_alt1_Q) 
    plot_beurling_walk(beurling_nums_alt2_Q) 
    bp1_last = beurling_nums_alt1_Q[-1]
    bp2_last = beurling_nums_alt2_Q[-1]

    print("\nbeurling nums q:", len(beurling_nums_alt1_Q), np.abs(bp1_last[0]))
    print("beurling nums p:", len(beurling_nums_alt2_Q), np.abs(bp2_last[0]))
    print("\nZero forcing at", s_0, "with alpha = ", alpha)
    print("On primes coming from", beurling_config['q_function'])

    print("s0",s_0)

    for s in (s_0 - 0.05, s_0, s_0 + 0.05, s_0 + 0.10, s_0 + 10*1j, s_0 + 0.10 - 15*1j): 

        #s = sigma + t*1j
        eta_alt_Q, zeta_alt1_Q, arr_eta_alt1_sum = compute_beurling_dirichlet_series(beurling_nums_alt1_Q, s) 
        eta_alt_Q, zeta_alt2_Q, arr_eta_alt2_sum = compute_beurling_dirichlet_series(beurling_nums_alt2_Q, s) 
        eta_alt_P, zeta_P, arr_eta_P_sum = compute_beurling_dirichlet_series(beurling_nums_P, s) 
        F = zeta_alt1_Q / zeta_alt2_Q

        maxL2 = len(arr_eta_P_sum)
        arr_zeta_Q_dirichlet = (zeta_alt1_Q / zeta_alt2_Q) * arr_eta_P_sum / (1 - 2**(1-s))

        Z1 = arr_zeta_Q_dirichlet[int(0.25*maxL2)]
        Z2 = arr_zeta_Q_dirichlet[int(0.50*maxL2)]
        Z3 = arr_zeta_Q_dirichlet[int(0.75*maxL2)]
        Z4 = arr_zeta_Q_dirichlet[-1]

        print("\ns =", s)
        print("Z1 =", np.abs(Z1))  
        print("Z2 =", np.abs(Z2))   
        print("Z3 =", np.abs(Z3))    
        print("Z4 =", np.abs(Z4))  

        plot_Euler = 'F' # options: 'F', 'zeta_Q_via_F', 'zeta_Q' 

        if plot_Euler == 'F':

            # get transition products F(s, k) recursively
            arr_F_prod = np.zeros(M, dtype=complex)
            arr_F_prod[0] = 1

            for k in range(1, M):
                arr_F_prod[k] = arr_F_prod[k-1] * (1 - q_alt2_values[k-1]**(-s))  / (1 - q_alt1_values[k-1]**(-s))
            # plot Euler transition product (successive approx. as you add more factors) 
            ones = np.ones(M)
            # plt.figure(figsize=(8, 4))
            oscill_data_F = get_phi_and_dots(s, F, 1.0, arr_F_prod, ones, beurling_config) 
            oscill_plot(arr_k_F, oscill_data_F, F, part='abs', t_0 = s_0.imag)

            plt.plot(arr_k_F, np.abs(arr_F_prod), lw=0.4, color = 'black', label = '|F(s,n)| via Euler')
            plt.axhline(y=np.abs(F), color='red', linestyle='--', linewidth=0.4, label = f"s = {s.real:.2f} {s.imag:+.2f}i") ## label=f'|F(s)| at s={s}')
            plt.legend()
            plt.show()

        elif plot_Euler == 'zeta_Q':

            # pure Euler for Q rather than Q = F*P as in plot_Euler='zeta_Q_via_F'
            eta_alt_Q, zeta_Q, arr_eta_Q_sum = compute_beurling_dirichlet_series(beurling_nums_Q, s) 
            arr_Z_prod_Q = np.zeros(len(q_values), dtype=complex)
            arr_Z_prod_Q[0] = 1
            for k in range(1, len(q_values)):
                arr_Z_prod_Q[k] = arr_Z_prod_Q[k-1] * 1  / (1 - q_values[k-1]**(-s))
            ones = np.ones(len(q_values))
            # plt.figure(figsize=(8, 4))
            oscill_data_Z_Q = get_phi_and_dots(s, zeta_Q, 1.0, arr_Z_prod_Q, ones, beurling_config) 
            oscill_plot(arr_k_Q, oscill_data_Z_Q, zeta_Q, part='abs', t_0 = s_0.imag)
            plt.plot(arr_k_Q, np.abs(arr_Z_prod_Q), lw=0.4, color = 'black', label = '|Z_Q(s,n)| via Euler')
            plt.axhline(y=np.abs(zeta_Q), color='red', linestyle='--', linewidth=0.4, label = f"s = {s.real:.2f} {s.imag:+.2f}i") ## label=f'|F(s)| at s={s}')
            plt.legend()
            plt.show()

        elif plot_Euler == 'zeta_Q_via_F':

            # much better than plot_Euler='zeta_Q' b/c combines Euler for P with Dirich. for F
            arr_Z_prod_P = np.zeros(len(p_values), dtype=complex)
            arr_Z_prod_P[0] = 1
            for k in range(1, len(p_values)):
                arr_Z_prod_P[k] = arr_Z_prod_P[k-1] * 1  / (1 - p_values[k-1]**(-s))
            arr_Z_prod_Q = F * arr_Z_prod_P
            ones = np.ones(len(q_values))
            # plt.figure(figsize=(8, 4))
            zeta_Q = F * zeta_P
            oscill_data_Z_Q = get_phi_and_dots(s, zeta_Q, 1.0, arr_Z_prod_Q, ones, beurling_config)  
            oscill_plot(arr_k_Q, oscill_data_Z_Q, zeta_Q, part='abs', t_0 = s_0.imag)
            plt.plot(arr_k_P, np.abs(arr_Z_prod_Q), lw=0.4, color = 'black', label = '|Z_Q(s,n)| via Euler')
            plt.axhline(y=np.abs(zeta_Q), color='red', linestyle='--', linewidth=0.4, label = f"s = {s.real:.2f} {s.imag:+.2f}i") 
            plt.legend()
            plt.show()

        # plot ratio of Dirichlet as alt. to Euler
        arr_k_zeta_Q = list(range(len(arr_zeta_Q_dirichlet)))
        plt.plot(arr_k_zeta_Q, np.abs(arr_zeta_Q_dirichlet), color = 'green', lw = 0.4, label = '|F(s,n)| via Dirichlet')
        plt.axhline(y=np.abs(arr_zeta_Q_dirichlet[-1]), color='red', linestyle='--', linewidth=0.4, label = f"s = {s.real:.2f} {s.imag:+.2f}i") 
        plt.legend()
        plt.show()

    return()


#---------------------------------------------------
# Test recursive formula for amplitudes
#---------------------------------------------------

from mpmath import mp, mpf, mpc, mpmathify, log, exp, pi, nint, floor, ceil
mp.dps = 16

def to_mp(x):

    if isinstance(x, (complex, np.complexfloating)):
        return mpc(float(x.real), float(x.imag))
    if isinstance(x, (int, np.integer)):
        return mpf(int(x))
    if isinstance(x, (float, np.floating)):
        return mpf(float(x))
    return mpmathify(x)          # handles mpf, mpc, strings


def q_branch(w, A, s, mode='nearest'):

    # Return q with q**(-s) = w, choosing the branch by modulus.
    # mode='nearest': |q| closest to A in log scale (bias ~ 0)
    # mode='above'  : smallest |q| with |q| >= A

    # q such that q**(-s) = w, branch chosen by modulus (vectorized).
    w = np.asarray(w, dtype=np.complex128)
    A = np.abs(np.asarray(A))
    s = complex(s)
    sig, t = s.real, s.imag
    if t == 0:
        raise ValueError("t = 0: modulus does not depend on the branch")

    den = sig*sig + t*t
    delta = 2*np.pi*t/den
    L = np.log(w)                       # principal log
    c0 = -(L.real*sig + t*L.imag)/den
    x = (c0 - np.log(A))/delta

    if mode == 'nearest':
        m = np.rint(x)
    elif delta > 0:                     # 'above': smallest |q| >= A
        m = np.floor(x)
    else:
        m = np.ceil(x)

    return np.exp(-(L + 2j*np.pi*m)/s)


def recursive_amplitudes(s, zeta_P_s, p_values, arr_k, modify=True):

    # Recursive amplitudes to compute Z or F via Euler product
    eta_P_s, zeta_P_s, arr_eta_sum = compute_beurling_dirichlet_series(beurling_nums_P, s) 

    # compute phi: phi + t log(k_j log k_j) = 2*Pi*j, where Z(s;k_j) is a peak at beginning of cycle j
    arr_Z_prod = np.zeros(N, dtype=complex)
    arr_Z_prod[0] = 1 / (1 - p_values[0]**(-s))
    for k in range(1, N):
        arr_Z_prod[k] = arr_Z_prod[k-1] * 1 / (1 - p_values[k]**(-s))
    ones = np.ones(N)
    oscill_data = get_phi_and_dots(s, zeta_P_s, ones, arr_Z_prod, p_values, beurling_config)
    phi = oscill_data['phi']

    # compute amplitudes based on phi and zeta_P_s
    exp_i_phi = np.exp(1j * phi)
    arr_amplitudes = np.zeros(N, dtype=complex) 
    arr_beurling_wave = np.zeros(N, dtype=complex) 
    arr_beurling_wave[0] = exp_i_phi * np.exp(1j * s.imag * np.log(llambda(0)))
    arr_amplitudes[0] =  (arr_Z_prod[0] - zeta_P_s) / arr_beurling_wave[0]

    for k in range(1, N):
        F_ratio = (arr_Z_prod[k] - zeta_P_s) / (arr_Z_prod[k-1] - zeta_P_s)
        arr_beurling_wave[k] = exp_i_phi * np.exp(1j * s.imag * np.log(llambda(k))) 
        arr_amplitudes[k] = arr_amplitudes[k-1] * F_ratio * arr_beurling_wave[k-1] / arr_beurling_wave[k] 

        # check if Z_check_k = arr_Z_prod[k] 
        # Z_check_k = zeta_P_s + arr_amplitudes[k] * arr_beurling_wave[k]   
        # print("check recursion:", k, Z_check_k, arr_Z_prod[k])  

    plt.plot(arr_k, np.abs(zeta_P_s + arr_amplitudes), lw = 0.4, color = 'red', label='|Amplitudes(s, n)|')  
    plt.plot(arr_k, np.abs(arr_Z_prod), lw = 0.4, color = 'black', label='|Zeta(s, n)|')
    plt.axhline(y=np.abs(zeta_P_s), color='green', linewidth=0.4, label='|Zeta(s)| baseline')
    plt.legend() ## loc='best')
    plt.show()   

    # create modified Z with same amplitudes & phi by changing mu at some s, and thus the p_k
    p_alt_values = np.zeros(N, dtype=complex) 
    p_alt_values[0] = 2
    for k in range(1, N):
        num = arr_amplitudes[k] * np.exp(1j * s.imag * np.log(llambda(k)))
        den = arr_amplitudes[k-1] * np.exp(1j * s.imag * np.log(llambda(k-1)))
        rho = num / den
        if not modify:
            # for consistency check
            mu_k = zeta_P_s / arr_Z_prod[k-1]    # correct mu_k
        else:
            mu_k = 1 + (-1)**k / p_values[k]     # modify Z by changing mu (must satisfy mu -> 1 as k grows)
        # factor_check_s = (p_k)^(-s), now i need to retrieve p_k from it
        factor_check_s = (1 - 1/(mu_k + (1 - mu_k)*rho))
        factor_true_s = p_values[k]**(-s)        # factor_true_s = factor_check_s if mu_k = zeta_P_s/arr_product[k-1] 
        q_k = q_branch(factor_check_s, p_values[k], s, mode='nearest')
        p_alt_values[k] = q_k

    p_alt_values[0:4] = np.copy(p_values[0:4])
    beurling_nums_alt_P = generate_sorted_beurling(p_alt_values, N, beurling_config['p_power'])
    eta_alt_P, zeta_alt_P, arr_eta_alt_sum = compute_beurling_dirichlet_series(beurling_nums_alt_P, s) 
    plot_beurling_walk(beurling_nums_alt_P)  
    print()
    print("Old vs new zeta:", np.abs(zeta_P_s), np.abs(zeta_alt_P))

    # check: if mu_k = zeta_P_s/arr_Z_prod[k-1], then Z_alt_prod = Z_prod
    Z_alt_prod = 1
    match = True
    for k in range(N):
        Z_alt_prod *= 1 / (1 - p_alt_values[k]**(-s)) 
        beurling_wave_k = exp_i_phi * np.exp(1j * s.imag * np.log(llambda(k)))
        Z_prod = zeta_P_s + arr_amplitudes[k] * beurling_wave_k
        if np.abs(Z_alt_prod - Z_prod) > 0.00001:
            match = False
            # print("Mismatch Z_alt_prod vs Z_prod:", k, Z_alt_prod, Z_prod)
    print("If modify = False, we must have Z_alt_prod[k] = Z_prod[k]")
    print("Do we have Z_alt_prod[k] = Z_prod[k] ?", match)
    print("Here modify =", modify)
    return()


#---------------------------------------------------
# MAIN
#---------------------------------------------------

def compute_all_products(s_list, beurling_config):

    N = beurling_config['N']
    n_iter = beurling_config['n_iter']
    mode = beurling_config['mode']
    q_values = beurling_config['q_values']
    p_values = beurling_config['p_values']
    part = beurling_config['part']
    show_plots = beurling_config['show_plots']
    beurling_nums_Q = beurling_config['beurling_nums_Q'] 
    beurling_nums_P = beurling_config['beurling_nums_P'] 

    for s in s_list: 

        arr_F = np.ones(N)
        arr_F_N = []
        arr_delta = []
        arr_r = [] 
        arr_prime_matches = []
        q_values_r = np.copy(q_values)
        print("\nWorking with s =", s, "\n") 
        eta_Q_s, zeta_Q_s, arr_eta_Q_sum = compute_beurling_dirichlet_series(beurling_nums_Q, s) 
        eta_P_s, zeta_P_s, arr_eta_P_sum = compute_beurling_dirichlet_series(beurling_nums_P, s)
        arr_k, arr_F_direct = direct_compute_F(s, q_values, p_values)
        plt.figure(figsize=(10, 5))

        # 1. general computations; plot each companion curve F_r and leading curve F
        for r in range(1, n_iter + 1): 
            print("r = %3d / %3d" % (r, n_iter))
            arr_k, arr_F_r, q_values_r = compute_F_r(s, r, q_values_r, beurling_config)
            matches = np.abs(np.subtract(p_values, q_values_r)) < 0.00001  
            first_failure = np.argmin(matches)
            if first_failure == 0 and matches[0]:
                prime_matches = len(matches)
            else:
                prime_matches = first_failure
            arr_prime_matches.append(prime_matches)
            arr_F = arr_F * arr_F_r 
            delta = 1-arr_F_r[-1]
            arr_r.append(r)
            arr_delta.append(delta)
            arr_F_N.append(arr_F[-1])
            plot_companion_curve_r(s, r, arr_F, arr_F_r, arr_F_direct, zeta_Q_s, arr_k, beurling_config)  

        # 2. how many p_k = q_{r,k} at r = n_iter? for which min_r this number is achieved, given N?
        prime_matches = np.abs(np.subtract(p_values, q_values_r)) < 0.00001  
        n_common_primes = arr_prime_matches[-1]
        min_r = 1 + arr_prime_matches.index(n_common_primes)
        print("\np_k = q_{r,k} up to k = %d out of %d,  at r = %d" % (n_common_primes, N, min_r))

        # 3. compute F_s based on N factors in each F_{r|r-1}(s), with 1 <= r <= n_iter
        F_s = arr_F[-1]               

        # 4. sanity check: F_s_check = zeta_P_s/zeta_Q_s with the zeta's computed via Dirichlet series
        beurling_nums_Q_r = generate_sorted_beurling(q_values_r, N, beurling_config['q_power'])
        print()
        eta_Q_r, zeta_Q_r, arr_eta_Q_r_sum = compute_beurling_dirichlet_series(beurling_nums_Q_r, s) 
        zeta_P_Fs = F_s * zeta_Q_s 
        zeta_s = fp.zeta(complex(s))        # obtained using the mpmath library
        F_s_check = zeta_P_s / zeta_Q_s     # or you can use: F_s_check = eta_P_s / eta_Q_s (exact same result)
        F_s_direct = arr_F_direct[-1]
        zeta_P_FFs = F_s_direct * zeta_Q_s 
        zeta_Q_r = zeta_Q_s * F_s

        # 5. oscillations: get ideal indices
        oscill_data = get_F_peaks(s, zeta_P_s, zeta_Q_s, arr_F_direct, beurling_config)
        zeta_black = oscill_data['zeta_black']
        zeta_green = oscill_data['zeta_green']
        zeta_orange = oscill_data['zeta_orange']

        F_true = oscill_data['F_true']
        phi = oscill_data['phi']
        if beurling_config['show_plots']:
            oscill_plot(arr_k, oscill_data, F_true, part)
            plt.show()

        # 6. check fast convergence of F_{r|r-1}(s) as r increases
        fast_chain_convergence_plot(arr_delta, arr_r, beurling_config)
        
        # 7. produce ouput data
        output_data = { 
            'n_common_primes':n_common_primes, 
            'min_r':min_r, 
            'zeta_Q_s':zeta_Q_s, 
            'zeta_Q_r':zeta_Q_r, 
            'zeta_P_s':zeta_P_s, 
            'zeta_P_Fs':zeta_P_Fs,
            'zeta_P_FFs':zeta_P_FFs,
            'zeta_s':zeta_s, 
            'F_s':F_s, 
            'F_s_check':F_s_check, 
            'zeta_black':zeta_black,
            'zeta_green':zeta_green,
            'zeta_orange':zeta_orange,
            'phi':phi,
        }

        print("---> zeta_s ~ zeta_P_s only if p_values are standard primes")
        for field in ('zeta_s','zeta_P_s','zeta_P_Fs','zeta_P_FFs','zeta_black',
                      'zeta_orange', 'zeta_green', 'zeta_Q_s','zeta_Q_r'): 
            value = get_part(output_data[field], part)
            print("%3s(%-11s): %8.6f" %(part, field, value)) 
        print()

        # 8. Zeta Euler product: subproduct convergence
        oscill_data_Z, oscill_data_1Factor = plot_Z_with_red_wave(s, zeta_P_s, p_values, arr_k, beurling_config)
        plot_cycle_GOF(s, oscill_data_Z, oscill_data_1Factor)

        # 9. Force a zero into a specific zeta
        force_zero(p_values, q_values) 

        # 10. Test recursive amplitude, create other zeta with modifications
        recursive_amplitudes(s, zeta_P_s, p_values, arr_k, modify=False)

    return(output_data)


N = 400000  # max k = number of q_k (same as number of p_k)
from sympy import prime, primerange
Primes = list(primerange(2, int(prime(N)) + 1))

beurling_config = {
    'N': N,                          # F_r based on N products; F based on N x n_iter products
    'Primes': Primes,                # standard primes
    'q_function': 'primes',          # options: 'inverse_Li', 'primes', 'k_log_k', 'powered_primes'  
    'q_power': 1.1,                  # for 'powered_primes', q_k = (Primes_k)^q_power 
    'q_shift': False,                
    'q_shift_c': 1,                  # if 'q_shift' true, q_k += c*cos(d*k)*k^a/(log k)^b 
    'q_shift_a': 1,                  # if 'q_shift' true, q_k += c*cos(d*k)*k^a/(log k)^b 
    'q_shift_b': 1,                  # if 'q_shift' true, q_k += c*cos(d*k)*k^a/(log k)^b 
    'q_shift_d': 0,                  # if 'q_shift' true, q_k += c*cos(d*k)*k^a/(log k)^b 
    'q_perturb': False,              # if true, q_k += random noise

    'p_function': 'inverse_Li', # options: 'primes', 'k_log_k', 'inverse_Li'
    'p_perturb': False,      # if true, p_k += random noise
    'p_power': 1,            # currently unusued value

    'truncate': False,       # if true: for product F_{r|r-1}, replace fixed N by M1 < M2 < ... <= N 
    'theta': 0.50,           # for 'multiplicative' mode (theta ~ 1 => fast transition q_k to p_k; 0 < theta < 1)
    'n_iter': 30,            # F_s based on products F_{r|r-1}(s), r = 1, ..., n_iter   
    'mode': 'additive',      # options: 'additive', 'multiplicative'

    # Let delta(r,k) = q_mu * (r**q_r_boost) * (k^q_alpha) * ((log k)^q_beta)
    # new_q_k = old_q_k + max(-delta_k, min(delta_k, p_k - old_q_k))
    # goal: have new_q_k get closer to target p_k within the max allowed dispacement delta(r,k)

    'q_mu': 1,                # 'additive' mode: |q(r, k) - q(r-1,k)| capped at delta_k
    'q_alpha': 0.00,          # 'additive' mode: |q(r, k) - q(r-1,k)| capped at delta_k
    'q_beta': 1,              # 'additive' mode: |q(r, k) - q(r-1,k)| capped at delta_k      
    'q_r_boost': 0.5,         # 'additive' mode: |q(r, k) - q(r-1,k)| capped at delta_k
    'oscillator': 'theory',   # options: 'theory' (based on theory), 'observed' (based on observations)
    'view': 'zeta',           # plot Zeta_P = F_s * Zeta_Q if view = 'zeta'; plot F_s if view = 'F'
    'show_plots': True,       # do not produce / show plots if set to False
    'F_plot': 'arr_F',        # options: 'arr_F_r' (separate r factors that tend to 1) or 'arr_F' (cumulative product) 
    'part': 'abs',            # choose which part to show when plotting F ('abs', 'real', or 'imag') 
}

q_values = compute_q_primes(beurling_config)
p_values = compute_p_primes(beurling_config)
N = beurling_config['N']
beurling_nums_Q = generate_sorted_beurling(q_values, N, beurling_config['q_power'])
beurling_nums_P = generate_sorted_beurling(p_values, N, beurling_config['p_power'])
plot_beurling_walk(beurling_nums_P)  # choose P or Q for this plot
arr_M = np.arange(0, N+1, N // beurling_config['n_iter'])
 
beurling_config.update({
    'beurling_nums_Q': beurling_nums_Q,
    'beurling_nums_P': beurling_nums_P,
    'arr_M': arr_M,
})


##force_zero(p_values, q_values) ######## <<<<<<<<<<<<<<
##exit("caca")

s_list = ()  
for t in (40.918719012147495187, ): 
    s_list =  (*s_list, (0.60 + t*1j)) 

output_data = compute_all_products(s_list, beurling_config)
