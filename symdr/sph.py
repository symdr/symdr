from .sph_sums import SPHInclusiveSum, SPHExclusiveSum
from .utils import k, w
from functools import reduce
import sympy

def system_sph_dr(scheme, x_func, density_func, kernel_func, global_idx):
    funcs_terms = set.union(*[equation.atoms(sympy.Function) for equation in scheme])
    W = kernel_func
    funcs = set(function_term.func for function_term in funcs_terms)

    # Normal functions are linearised differently from x and kernel
    normal_funcs = funcs - {x_func, kernel_func}
    t = tuple(scheme[0].atoms(*normal_funcs))[0].args[1]

    # Constant solutions are generated for every normal function
    const_sol = {func: sympy.Dummy(f"{func.name}_c") for func in normal_funcs}
    
    # Amplitudes are generated for every normal function AND x function
    amps = {func: sympy.Dummy(f"{func.name}_0") for func in normal_funcs | {x_func}}

    # Wild variables for matching stuff in SPH sums since we're assuming a certain structure
    wild_idx = sympy.Wild("wild_idx")
    wild_kernel_mult = sympy.Wild("wild_mult")
    wild_kernel_order = sympy.Wild("wild_order")
    wild_sum_mult = sympy.Wild("wild_sum_mult")

    zero_sub = {amp: 0 for amp in amps.values()}  # For linearisation

    processed_system = []
    for equation in scheme:
        processed_equation = 0
        for addend in equation.as_ordered_terms():
            if addend.is_Derivative:
                # Assuming it is in the form of df(global_idx, t)/dt
                func = addend.args[0].func
                processed_addend = amps[func] * (-sympy.I * w)
            elif addend.atoms(SPHInclusiveSum, SPHExclusiveSum):
                # Assume it only has a single SPH sum
                # Works if the sum itself is multiplied by anything
                sum_objs = addend.atoms(SPHInclusiveSum, SPHExclusiveSum)
                sph_sum = tuple(sum_objs)[0]

                sum_mult = addend.match(wild_sum_mult * sph_sum)[wild_sum_mult]
                
                summand = sph_sum.function * sum_mult
                sum_idx = sph_sum.index
                sum_excl = sph_sum.excluded if hasattr(sph_sum, "excluded") else None
                sph_sum_mold = lambda expr: SPHInclusiveSum(expr, sum_idx) if sum_excl is None else SPHExclusiveSum(expr, sum_idx, sum_excl)

                # Separating the summand into kernel's multiplier and kernel itself
                # Assume the global index comes first (fix later)
                r_ab = x_func(global_idx, t) - x_func(sum_idx, t)
                match_dict = summand.match(wild_kernel_mult * W(wild_kernel_order, r_ab))
                kernel_mult = match_dict[wild_kernel_mult]
                kernel_order = match_dict[wild_kernel_order]

                # Sub perturbation into kernel multiplier (normal funcs are arount a constant, xs are arount themselves)
                new_kernel_mult = kernel_mult.replace(lambda expr: expr.func in normal_funcs, lambda expr: const_sol[expr.func] + amps[expr.func] * (sympy.exp(sympy.I * k * (x_func(expr.args[0], t) - x_func(global_idx, t)))))
                new_kernel_mult = new_kernel_mult.replace(x_func(wild_idx, t), lambda wild_idx: x_func(wild_idx, t) + amps[x_func] * (sympy.exp(sympy.I * k * (x_func(wild_idx, t) - x_func(global_idx, t)))))

                # Linearise kernel itself (W(n)_ab -> W(n)_ab + W(n+1)_ab * r_ab)\
                dr_ab = amps[x_func] * (1 - sympy.exp(sympy.I * k * r_ab))
                new_kernel_deriv = W(kernel_order, r_ab) + W(kernel_order + 1, r_ab) * dr_ab  # Assuming kernel_arg is r_ab

                # Linearise the expression
                raw_addend = new_kernel_mult * new_kernel_deriv
                linearised_addend = sph_sum_mold(raw_addend.subs(zero_sub)) + sum(sph_sum_mold(raw_addend.diff(amp).subs(zero_sub)) * amp for amp in amps.values())
                linearised_addend = linearised_addend.replace(lambda expr: isinstance(expr, (SPHInclusiveSum, SPHExclusiveSum)) and expr.function == 0, lambda expr: 0)
                processed_addend = linearised_addend
            else:
                # Sub in a perturbation and linearise
                raw_addend = addend.replace(lambda expr: expr.func in normal_funcs, lambda expr: const_sol[expr.func] + amps[expr.func] * (sympy.exp(sympy.I * k * (x_func(expr.args[0], t) - x_func(global_idx, t)))))
                processed_addend = raw_addend.subs(zero_sub) + sum(raw_addend.diff(amp).subs(zero_sub) * amp for amp in amps.values())
            processed_equation += processed_addend
        processed_system.append(processed_equation)

    matrix = sympy.linear_eq_to_matrix(processed_system, amps.values())[0]
    adr = matrix.det("laplace").as_poly(w)  # Laplace worked
    return matrix, adr, const_sol
