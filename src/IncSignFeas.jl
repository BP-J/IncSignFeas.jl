module IncSignFeas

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

# useful packages
using Dates                             # to print the date
using LinearAlgebra                     # null space, qr factorization, norms...
using LinearAlgebraX                    # exact computations for the raitonal case
# using Gurobi                            # Gurobi solver # in Project.toml Gurobi = "2e9cd046-0924-5485-92f1-d5272153d98b"
using GLPK                              # GLPK solver
using HiGHS                             # HiGHS solver
using JuMP                              # Mathematical Programming package
using Printf                            # printing with @printf
using TickTock                          # simple time measurement
using Suppressor                        # removing undesirable printings 
using ElasticArrays                     # for a new structure
using RowEchelon                        # for the alternate stem computation with echelon form
using StatsBase                         # for the sample function (generation of data)
using Random                            # for randomness in the generation
using Combinatorics                     # for some instance generation
using DataFrames                        # to gather data in some organized output
using DelimitedFiles                    # to treat various types of files
using SolverBenchmark                   # for performance profiles
using BenchmarkProfiles                 # for performance profiles
using Plots                             # for performance profiles

### other files
include("isf_tools.jl")                     # short functions/structures/... used in the rest
# has to be done first as it defines types and so on
include("isf_allsv_from_indices_lin.jl")    # individual computation for a subset of columns
include("isf_allsv_from_indices_aff.jl")    # individual computation for a subset of columns
include("isf_allsv_from_indices_comp.jl")   # individual computation for a subset of columns
include("isf_allsv_lin.jl")                 # stem vectors in the linear case (V)
include("isf_allsv_lin_Wechelon.jl")        # stem vectors in the linear case (V) with echelon forms 
include("isf_allsv_lin_Wechelon_rec.jl")    # stem vectors in the linear case (V) with echelon forms - rec part
include("isf_allsv_aff.jl")                 # stem vectors in the affine case (Vt)
include("isf_allsv_aff_Wechelon.jl")        # stem vectors in the affine case (Vt) with echelon forms
include("isf_allsv_aff_Wechelon_rec.jl")    # stem vectors in the affine case (Vt) with echelon forms - rec part
include("isf_allsv_comp.jl")                # stem vectors in the compact case (V - Vt)
include("isf_allsv_comp_Wechelon.jl")       # stem vectors in the compact case (V - Vt) with echelon forms - rec part
include("isf_allsv_comp_Wechelon_rec.jl")   # stem vectors in the compact case (V - Vt) with echelon forms - rec part
#include("isf_benchmark_values.jl")         # tool used in other benchmarking functions
include("isf_bin_operations.jl")            # manipulations on binary vectors
include("isf_binary_tree_update.jl")        # manipulations on binary vectors
include("isf_bounds.jl")                    # Schlafli bounds
include("isf_check.jl")                     # to check options at the beginning
include("isf_choose_hard_options.jl")       # modifies the difficult options
include("isf_coherence.jl")                 # to check coherence of options
include("isf_cover_stem.jl")                # covering test
include("isf_cover_stem_bis.jl")            # covering test - second version
include("isf_echelonning.jl")               # echelonned form 
include("isf_feas.jl")                      # feasibility problems
include("isf_first_lin.jl")                 # initialization
include("isf_first_aff.jl")                 # initialization
include("isf_first_comp.jl")                # initialization
include("isf_first_rc2018.jl")              # initialization
include("isf_generation_affine.jl")         # creating affine instances, see also instances.jl
include("isf_generation_linear.jl")         # creating linear instances, see also instances.jl
include("isf_nod_lazy_completion.jl")       # recursive completion of the stems
include("isf_nod_lazy.jl")                  # lazy AD5 method
include("isf_noncolin.jl")                  # removing the duplicate vectors in the data
include("isf_ntype.jl")                     # heuristic B
include("isf_rec_lin.jl")                   # recursive call
include("isf_rec_aff.jl")                   # recursive call
include("isf_rec_comp.jl")                  # recursive call
include("isf_rec_nod.jl")                   # recursive call (stem vectors)
include("isf_rec_rc2018.jl")                # recursive call 
include("isf_somesv_lin.jl")                # a few stem vectors
include("isf_somesv_aff.jl")                # a few stem vectors
include("isf_somesv_comp.jl")               # a few stem vectors
include("isf_storing.jl")                   # when length is p, recursion stops
include("isf_sv_add.jl")                    # converts dual variables into stem vectors

include("instances.jl")                     # instances made as functions

### exports
export isf, readdlm, Options, Info, Values, isf_get_options, isf_get_info, isf_get_values, options_from_algo, options_rationals # not the end of isf_tools.jl
export isf_allsv_lin!, isf_allsv_from_indices_lin!, isf_allsv_from_indices_lin_r!, isf_allsv_aff!, isf_allsv_from_indices_aff!, isf_allsv_from_indices_aff_r!, isf_allsv_comp!, isf_allsv_from_indices_comp!, isf_allsv_from_indices_comp_r!
export isf_allsv_lin_Wechelon!, isf_allsv_lin_Wechelon_rec!, isf_allsv_lin_Wechelon_rec_r!, isf_allsv_aff_Wechelon!, isf_allsv_aff_Wechelon_rec!, isf_allsv_aff_Wechelon_rec_r!, isf_allsv_comp_Wechelon!, isf_allsv_comp_Wechelon_rec!, isf_allsv_comp_Wechelon_rec_r!
export isf_binary_minus, isf_binary_plus, isf_decrement_s, isf_increment_s, isf_binary_tree_update, isf_central_max, isf_noncentral_max, isf_check, isf_choose_wechelon_option!, isf_choose_svsprods_option!, isf_coherence!
export isf_cover_stem_lin, isf_cover_stem_aff, isf_cover_stem_comp, isf_cover_stem_lin_bis, isf_cover_stem_aff_bis, isf_cover_stem_comp_bis, echelonned_form!, isf_feas!, isf_feas_comp!, isf_noncolin!, isf_noncolin_r!, isf_ntype_lin, isf_ntype_aff, isf_ntype_comp, isf_nod_lazy_lin!, isf_nod_lazy_aff!, isf_nod_completion_lin!, isf_nod_completion_aff_sym!, isf_nod_completion_aff_asym!
export isf_first_lin!, isf_first_aff!, isf_first_comp!, isf_first_rc2018!, isf_rec_rc2018!, isf_rec_lin!, isf_rec_aff!, isf_rec_comp!, isf_rec_nod!, isf_rec_nod_comp!
export isf_somesv_lin!, isf_somesv_aff!, isf_somesv_comp!, isf_storing!, isf_storing_comp!, isf_sv_add_lin!, isf_sv_add_aff!, isf_sv_add_comp!

export gen_2d_4_20, gen_2d_5_20, gen_2d_6_20, gen_2d_7_20, gen_2d_8_20, gen_srand_8_20_2, gen_srand_8_20_4, gen_srand_8_20_6
export gen_rand_2_8, gen_rand_4_8, gen_rand_4_9, gen_rand_5_10, gen_rand_4_11, gen_rand_5_13, gen_rand_6_12, gen_rand_7_14, gen_rand_7_15, gen_rand_8_16, gen_rand_9_17
export gen_ratio_3_20_07, gen_ratio_3_20_09, gen_ratio_4_20_07, gen_ratio_4_20_09, gen_ratio_5_20_07, gen_ratio_5_20_09, gen_ratio_6_20_07, gen_ratio_6_20_09, gen_ratio_7_20_07, gen_ratio_7_20_09
export gen_perm_4, gen_perm_5, gen_perm_6, gen_perm_7, gen_perm_8
export gen_threshold_4, gen_threshold_5, gen_threshold_6, gen_resonance_4, gen_resonance_5, gen_resonance_6, gen_demicube_5, gen_demicube_6, gen_demicube_7
export gen_crosspoly_6, gen_crosspoly_7, gen_crosspoly_8, gen_crosspoly_9, gen_crosspoly_10, gen_crosspoly_11, gen_crosspoly_12, gen_crosspoly_13

export list_rand, list_srand, list_2d, list_ratio, list_perm, list_threshold, list_resonance, list_crosspoly, list_demicube
export list_total, list_short, list_small
# --------------------------------------------------


#  JPD
include("../test/isf_tables.jl")
export tables_affine
# JPD

###

# This file sets up the useful tools used for the computation of the 
# 'sign vector set' of a matrix Vt = [V;T] representing an arrangement 
# of hyperplanes. Vt is assumed to be of the form [vt_1, ... vt_p]
# where vt_i = (v_i, τ_i) is of dimension n+1, the last 'coordinate' playing 
# particuar role, the hyperplane H_i being defined by {x ; (v_i, x) = τ_i}
#
# The goal is to compute the sign vectors s in {-1, +1}^p such that 
# the system s .* (V' * x - T') > 0 has a solution xs of size n. 
#
# Important notation: it is possible to compute a central arrangement,
# i.e., where all the τ_i = 0 (so T = 0).The code checks whether 
# this holds and if so launches slightly simpler computations. 

# Various options allow the user to tune the code, though it is assumed 
# the options are coherent with the data: for instance, if the arrangement
# is not symmetric, it is assumed the user did not say it was.

# TBD

# . options.symmetry: [boolean] describes if the arrangement is symmetric: 
# if unknown, say false and the code checks it
# . options.s: [integer] if 1, store the feasible s's in info.s
# . options.bestv (integer in [0:3]): can be used to modify the order in
# which the vectors (columns of V) are considered for constructing the
# S-tree (only the value 3 is actually documented and evaluated in the
# paper):
# == 0: no modification of the order;
# == 3: a reodering of the vectors is made so that the number of nodes
#       of the S-tree decreases (and therefore the number of LOP to
#       solve);
# . options.dvnear0 (logical): is true, the S-tree algorithm constructs
#   two descendants when v'*d is in a specific interval surrounding zero
#   (v is the new considered vector)

# . options.agorithm: [integer] as described, except for D4, 
# other letters suppose the modifications with previous letters 
# are also included: B means A and B, D2 means A, B, C, D2
# == 0:  original algorithm from Rada and Cerny [no modification]
# == 1:  RC algorithm with modification A  (At)
# == 2:  RC algorithm with modification B  (Bt)
# == 3:  RC algorithm with modification C  (Ct)
# == 4:  RC algorithm with modification D1 (Dt_1)
# == 5:  RC algorithm with modification D2 (Dt_2)
# == 6:  RC algorithm with modification D3 (Dt_3)
# == 7:  RC algorithm with modification D4 (Dt_4)
# == 8:  compact algorithm with no modification 
# == 9:  compact algorithm with modification A  (At)
# == 10: compact algorithm with modification B  (Bt)
# == 11: compact algorithm with modification C  (Ct)
# == 12: compact algorithm with modification D1 (Dt_1)
# == 13: compact algorithm with modification D2 (Dt_2)
# == 14: compact algorithm with modification D3 (Dt_3)
# == 15: compact algorithm with modification D4 (Dt_4)
#
# On return
# . info is a structure giving information on the run
# - info.flag: diagonis
# == 0: the required job has been realized;
# == 1: an input argument is wrong;
# == 2: nothing to do since V has no column,
# == 3: one of the vectors V(:,i) vanishes (then no solution),
# == 4: a pointed cone and its handle are not compatible
# (implementation or rounding error);
# == 5: at least a vector is opposite to another one, in which case
# the problem has no solution;
# == 6: the QP solver fails;
# == 9: a technical problem is encountered, which requires
# improvements of the code;
# - info.ns = half the number of sign vectors;
# - info.nsc = number of sign vectors in info.sclst;
# - info.s = half of the feasible sign vectors if options.s == true;
# - info.sclst = cell array of size (info.nsc,1) containing half of a
# root of infeasible sign vectors if options.sclst == 1; half of
# the infeasible sign vectors if options.sclst == 2; the rows of
# info.sclst is itself a cellarray of size (1,p) that gives binary
# vectors (when options.sclst == 1, some of the cell may by empty,
# meaning that they can take the values 0 or 1);

# const GUROBI_ENV = Gurobi.Env() # for Gurobi usage, removed for the Package version due to licensing issues. 

"""
`info = isf(Vt, options)`

Realize the computations of the isf code with `options`
on the arrangement defined by `Vt`. The parameters 
`options` are best initialized with 
`options = options_from_algo(13, false); # 13 chooses an algorithm`
and `Vt` defines an arrangement where each column represents a 
hyperplane, the right-hand-side being the last coordinate and the
other coordinates being the normal. 
If the planes all contain the origin, initialize with 
`options = options_from_algo(5, true);`
instead and no need to add a line of zeros to the defining matrix.
"""
function isf(Vt::Matrix, options::Options)
    ## main fuction, initial call
    ## calls the other (sub)functions along the warranty

    mem_options = deepcopy(options)
    @suppress begin
        tick()
    end

    values = Values(0, 1, 2, 3, 4, 5, 6)    
    info = isf_get_info()

    if ~(options isa Options)
        info.flag = values.fail_argument
        throw(DomainError(options, "options is not well initialized")) 
        return info
    end
    
    if isempty(options.tol_hpp)
        options.tol_hpp = zeros(Float64, size(Vt, 2))
    end

    if length(options.tol_hpp) != size(Vt, 2)
        info.flag = values.fail_argument
        throw(DomainError(options, "options.tol_hpp is incorrect"))
        return info
    end

    options, info = isf_check(options, values, info)
    if info.flag > 0
        return info
    end

    isf_coherence!(info, options, values)
    if info.flag > 0
        return Info
    end

    ## slightly different depending on options.symmetry
    ## it is assumed that, if options.symmetry = true, the user
    ## checked it and doesn't use a matrix whose last row is the τ_i
    ## if options.symmetry = false, the last row is checked
    # if !options.symmetry
    #     nn, p = size(Vt)
    #     n = nn-1
    #     Ttemp = Vt[nn, :] # the right-hand sides to be checked
    #     if norm(Ttemp) < 100*eps()
    #         options.symmetry = true
    #         Vt = Vt[1:n,:]          # the last row is nearly 0 and thus removed
    #     end
    # else
    #     n, p = size(Vt)
    # end
    if options.symmetry
        n, p = size(Vt)
    else
        nn, p = size(Vt)
        n = nn-1
    end

    # dimensions checked
    if p == 0
        info.ns = 0
        info.flag = values.fail_argument
        return info
    end

    if n == 0
        info.ns = 0
        info.flag = values.fail_argument
        return info
    end

    # incremental/recursive calls
    
    if options.algorithm == 0       # original RC, no modifications at all
        isf_first_rc2018!(Vt, info, options, values)
    elseif options.algorithm <= 7   # ISF with the modifications
        if options.symmetry
            isf_first_lin!(Vt, info, options, values)
        else
            isf_first_aff!(Vt, info, options, values)
        end
    else                            # comp algorithm, only if options.symmetry == false
        isf_first_comp!(Vt, info, options, values)
    end

    info.cput_total = tok()

    if options.symmetry
        info.ns = 2*info.ns
    end

    for field in fieldnames(typeof(options))
        setfield!(options, field, deepcopy(getfield(mem_options, field)))
    end

    return info
end

end # for the module, must stay at the 'final' line