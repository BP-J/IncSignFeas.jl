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
 
# ns, info = brute_force_aff(V, options)

# Brute force algorithm listing the sign vectors by checking every 
# possible system, using a linear optimization problem. 
# Affine version, for matrices \tilde{V} = [V;tau] with tau = (tau_i)_i. 

include("../isf_tools.jl")
include("brute_force_minus.jl")
include("brute_force_print.jl")
include("brute_force_optim.jl")

"""
brute_force_aff(Vt, options)

Compute the sign vector set of the arrangement defined by the hyperplanes in `Vt`
using the parameters inside `options`. 

Proceeds by checking every possible sign vector, thus 2^p possibilities where 
p is the number of hyperplanes in `Vt`.
"""
function brute_force_aff(Vt, options)
    
    # time shenanigans
    date = Dates.format(now(), "yyyy-mm-dd HH:MM:SS")

    success = Int(0)
    ns = 0
    info = isf_get_info()
    info.flag = success

    n = size(Vt,1) - 1
    p = size(Vt,2)

    # brute force method
    # loop on the 2^p nodes: bvec = (s+1)/2 is the binary representation of s = (2*bvec)-1

    bvec = ones(Int, p)  # initial binary vector of ones, by convention
    ns = 0

    # main loop on half the binary vectors: by symmetry one can consider simply the ones for which 
    # bveec[1] = 1

    while true  # stopped by the binary updates
        
        # main sign vector
        VS = (2*bvec .- 1)' .* Vt
        d, val = brute_force_optim_aff(VS)
        if val < 0
            ns += 1
            push!(info.s, copy(bvec))
        end

        ### part with the opposite sign vector
        
        op_bvec = opposite(bvec)
        VS= (2*op_bvec .- 1)' .* Vt
        d, val = brute_force_optim_aff(VS)
        if val < 0
            ns += 1
            push!(info.s, copy(op_bvec))
        end

        # next binary vector

        b = brute_force_minus(bvec[2:p])

        if isempty(b)
            break
        end
        bvec[2:p] = b

    end

    return ns, info
end