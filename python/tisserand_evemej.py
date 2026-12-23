import math

MU_SUN = 1.3271244e11
AU = 149597870.7
DAY_IN_SEC = 86400

PLANET_A = {
    'Venus': 0.7233 * AU,
    'Earth': 1.0000 * AU,
    'Mars': 1.5237 * AU,
    'Jupiter': 5.2038 * AU
}

def get_vp(a_p):
    return math.sqrt(MU_SUN / a_p)

def calc_orbital_elements(ap, vp, v_inf, alpha):
    term1 = (v_inf / vp)**2
    term2 = 2 * (v_inf / vp) * math.cos(alpha)

    denom = 1 - term1 - term2
    if denom <= 0: return -1, -1

    a = ap / denom
    ratio = ap / a
    inside_sqrt = 1 - ratio * (0.5 * (3 - ratio - term1))**2

    if inside_sqrt < 0 or a < 0:
        return -1, -1

    e = math.sqrt(inside_sqrt)
    return a, e

def calc_arrival_vinf(a, e, a_p_arr):
    v_p_arr = get_vp(a_p_arr)
    T = (a_p_arr / a) + 2 * math.sqrt((a / a_p_arr) * max(0, 1 - e**2))
    inside_sqrt = 3 - T

    if inside_sqrt < 0:
        return -1
    return v_p_arr * math.sqrt(inside_sqrt)

def time_of_flight(a, e, r1, r2, transfer_type):
    n = math.sqrt(MU_SUN / a**3)
    T_period = 2 * math.pi / n / DAY_IN_SEC

    cos_E1 = max(-1.0, min((1 - r1/a) / e, 1.0))
    cos_E2 = max(-1.0, min((1 - r2/a) / e, 1.0))

    E1 = math.acos(cos_E1)
    E2 = math.acos(cos_E2)

    M1 = E1 - e * math.sin(E1)
    M2 = E2 - e * math.sin(E2)

    t1 = M1 / n / DAY_IN_SEC
    t2 = M2 / n / DAY_IN_SEC

    if transfer_type == 'O-O':
        tof = t2 - t1
        if tof < 0: tof += T_period
    elif transfer_type == 'O-I':
        tof = T_period - t2 - t1
    elif transfer_type == 'I-O':
        tof = t1 + t2
    elif transfer_type == 'I-I':
        tof = t1 - t2
        if tof < 0: tof += T_period
    else:
        tof = abs(t2 - t1)

    return tof

def minimize_sweep(func, bounds, steps=5000):
    best_x = bounds[0]
    min_val = float('inf')

    a, b = bounds
    for i in range(steps + 1):
        x = a + (b - a) * i / steps
        val = func(x)
        if val < min_val:
            min_val = val
            best_x = x

    return best_x, min_val

def simulate_leg(dep_planet, arr_planet, v_inf_dep, target_v_inf_arr, transfer_type):
    ap_dep = PLANET_A[dep_planet]
    vp_dep = get_vp(ap_dep)
    ap_arr = PLANET_A[arr_planet]

    def objective(alpha):
        a, e = calc_orbital_elements(ap_dep, vp_dep, v_inf_dep, alpha)
        if a == -1: return 999

        r_peri = a * (1 - e)
        r_apo = a * (1 + e)
        if not (r_peri <= ap_arr * 1.01 and r_apo >= ap_arr * 0.99):
            return 999

        v_inf_arr = calc_arrival_vinf(a, e, ap_arr)
        if v_inf_arr == -1: return 999

        return abs(v_inf_arr - target_v_inf_arr)

    best_alpha, min_diff = minimize_sweep(objective, bounds=(0, math.pi))

    if min_diff == 999:
        return best_alpha, -1, -1, -1, 0

    a, e = calc_orbital_elements(ap_dep, vp_dep, v_inf_dep, best_alpha)
    v_inf_arr = calc_arrival_vinf(a, e, ap_arr)
    tof_days = time_of_flight(a, e, ap_dep, ap_arr, transfer_type)

    return best_alpha, a, e, v_inf_arr, tof_days

if __name__ == "__main__":
    print("JUICE Trajectory Preliminary Simulation (Tisserand Graph Method)\n")
    print("-" * 105)
    print(f"{'Leg':<15} | {'Type':<4} | {'v_dep':<6} | {'Target v_arr':<12} | {'Calc v_arr':<10} | {'Pump Angle':<12} | {'Calc ToF':<8} | {'Paper ToF'}")
    print("-" * 105)

    juice_sequence = [
        ('Earth', 'Venus',  3.5,  6.0,  'O-I', 155),
        ('Venus', 'Earth',  6.0,  9.0,  'I-I', 281),
        ('Earth', 'Mars',   9.0, 10.0,  'I-O', 167),
        ('Mars',  'Earth', 10.0, 11.5,  'O-O', 508),
        ('Earth', 'Jupiter',11.5, 6.0,  'O-I', 1083)
    ]

    total_tof = 0

    for leg in juice_sequence:
        dep, arr, v_dep, v_arr, t_type, paper_tof = leg
        leg_name = f"{dep} -> {arr}"

        alpha, a, e, v_arr_calc, tof = simulate_leg(dep, arr, v_dep, v_arr, t_type)

        if v_arr_calc == -1:
            print(f"{leg_name:<15} | {t_type:<4} | {v_dep:<6.1f} | {v_arr:<12.1f} | {'FAILED':<10} | {'-':<12} | {'-':<8} | {paper_tof}")
            continue

        alpha_deg = math.degrees(alpha)
        total_tof += tof

        print(f"{leg_name:<15} | {t_type:<4} | {v_dep:<6.1f} | {v_arr:<12.1f} | {v_arr_calc:<10.2f} | {alpha_deg:>8.1f} deg | {tof:>8.1f} | {paper_tof}")

    print("-" * 105)
    print(f"Total Estimated Time of Flight: {total_tof:.1f} days ({total_tof/365.25:.2f} years)")
    print("Total from paper: 2194 days (6.0 years)")
