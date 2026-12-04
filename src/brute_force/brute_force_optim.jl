#-----------------------------------------------------------------------
#-----------------------------------------------------------------------
# Version 1.1, 2026.
#
# If you found this piece of software useful, please cite the paper:
# J.-P. Dussault, J.Ch. Gilbert, B. Plaquevent-Jourdain,
# "Primal and Dual Approaches for the Chamber Enumeration
# of real hyperplane arrangements", 2026.
#
# Authors:
# - Jean-Pierre Dussault (Univ. of Sherbrooke, Canada),
# - Jean Charles Gilbert (INRIA, France),
# - Baptiste Plaquevent-Jourdain (INRIA & Univ. of Sherbrooke, Canada).
#
# Copyright 2026, INRIA (France) and Univ. of Sherbrooke (Canada).
#
# ISF is distributed under the terms of the Q Public License version
# 1.0.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the Q Public
# License version 1.0 for more details.
#
# You should have received a copy of the Q Public License version 1.0
# along with this program. If not, see
# <https://doc.qt.io/archives/3.3/license.html>.
#
#-----------------------------------------------------------------------
#-----------------------------------------------------------------------

# Feasibility functions for the brute force code. 
# Return the solutions of the optimization problems of tested sign vectors.

# d, val = brute_force_optim_lin(M)
# d, val = brute_force_optim_aff(M)

# Returns a direction d sch that M' * d > 0, and [] otherwise,
# done by checking the value of the linear optimization problem
#
# { min t 
# { M' *d + t*e >= 0
# { t >= -1
# 
# is negative (e = [1,...,1]) 

"""
brute_force_optim_lin(M)

Verifies feasibility of the linear system represented by the matrix M, i.e., 
if there is a direction d verifying M' * d > 0, done by 
checking if the value of the following LOP is negative.
{ min t 
{ M' *d + t*e >= 0
{ t >= -1
"""
function brute_force_optim_lin(M)

    n, p = size(M)

    # LOP data
    c      = zeros(n+1)
    c[n+1] = 1
    A      = -[[M' ; zeros(1,n)] ones(p+1,1)]
    rhs      = zeros(p+1)
    rhs[p+1] = 1

    ## Gurobi
    # model = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    # set_optimizer_attribute(model, "Method", -1)
    # set_optimizer_attribute(model, "OutPutFlag", 0)

    model = Model(options.optimizer)                        
    set_silent(model)                                       # avoid printings
    
    # HiGHS
    set_attribute(model, HiGHS.ComputeInfeasibilityCertificate(), false)
    set_optimizer_attribute(model, "simplex_strategy", 1)     # 2 and 3 correspond to other dual simplex methods with parallelism (see the og paper of HiGHS's authors)

    # GLPK
    # set_optimizer_attribute(model, "meth", GLP_DUAL)

    @variable(model, dt[1:n+1])
    @constraint(model, cons, A * dt <= rhs)
    @objective(model, Min, c' * dt)

    optimize!(model)

    d = JuMP.value.(dt)[1:n]
    t = JuMP.value.(dt)[n+1]

    return d, t
end

"""
brute_force_optim_aff(M)

Verifies feasibility of the affine system represented by the data M, 
whose last line is the coordinates of the affine planes, 
if there is a direction d verifying M' * d > 0, done by 
checking if the value of the following LOP is negative.
{ min t 
{ M[1:end-1,:]' *d + M[end,:] + t*e >= 0
{ t >= -1
"""
function brute_force_optim_aff(Vt)
    n = size(Vt, 1) - 1
    p = size(Vt, 2)
    
    V = Vt[1:n,:]
    T = Vt[n+1,:]

    c      = zeros(n+1)
    c[n+1] = 1
    A      = -[[V' ; zeros(1,n)] ones(p+1,1)]
    rhs      = zeros(p+1)
    rhs[1:p] = -T
    rhs[p+1] = 1

    ## Gurobi
    # model = Model(() -> Gurobi.Optimizer(GUROBI_ENV))
    # set_optimizer_attribute(model, "Method", -1)
    # set_optimizer_attribute(model, "OutPutFlag", 0)

    model = Model(options.optimizer)                        
    set_silent(model)                                       # avoid printings
    
    # HiGHS
    set_attribute(model, HiGHS.ComputeInfeasibilityCertificate(), false)
    set_optimizer_attribute(model, "simplex_strategy", 1)     # 2 and 3 correspond to other dual simplex methods with parallelism (see the og paper of HiGHS's authors)

    # GLPK
    # set_optimizer_attribute(model, "meth", GLP_DUAL)

    @variable(model, dt[1:n+1])
    @constraint(model, cons, A * dt <= rhs)
    @objective(model, Min, c' * dt)

    optimize!(model)

    d = JuMP.value.(dt)[1:n]
    t = JuMP.value.(dt)[n+1]

    return d, t
end
