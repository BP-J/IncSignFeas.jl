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

### File used to run some benchmark and comparisons - does not contain any function.

#include("../src/isf_main.jl")   JPD
#JPD
include("../src/isf_benchmark_values.jl")          # tool used in other benchmarking functions   
#JPD

# defines the groups of instances per types
# list_rand = ["rand_5_10", "rand_4_11", "rand_6_12", "rand_5_13", "rand_7_14", "rand_7_15", "rand_8_16", "rand_9_17"] # "rand_2_8", "rand_4_8", "rand_4_9", 
# list_2d = ["2d_5", "2d_6", "2d_7", "2d_8"] # "2d_4", 
# list_srand = ["srand_8_20_2", "srand_8_20_4", "srand_8_20_6"]
# list_perm = ["perm_5", "perm_6", "perm_7", "perm_8"]
# list_ratio = ["ratio_5_20_07", "ratio_5_20_09", "ratio_6_20_07", "ratio_6_20_09", "ratio_7_20_07", "ratio_7_20_09"] # "ratio_3_20_07", "ratio_3_20_09", "ratio_4_20_07", "ratio_4_20_09", 
# list_threshold = ["threshold_4", "threshold_5", "threshold_6"]
# list_resonance = ["resonance_4", "resonance_5", gen_resonance_6]
# list_demicube = ["demicube_5", "demicube_6", "demicube_7"]
# list_crosspoly = ["crosspoly_6", "crosspoly_7", "crosspoly_8", "crosspoly_9", "crosspoly_10", "crosspoly_11", "crosspoly_12", "crosspoly_13"]

# # list with all the instances
# list_total = [list_rand ; list_2d ; list_srand ; list_perm ; list_ratio ; list_threshold ; list_resonance ; list_demicube ; list_crosspoly]
# # list with less of the instances
# list_short = ["rand_5_10", "rand_6_12", "2d_5", "2d_6", "srand_8_20_2", "perm_5", "perm_6", "ratio_5_20_07", "ratio_5_20_09", "threshold_4", "resonance_4", "demicube_5", "crosspoly_6", "crosspoly_7"]


function tables_affine(list_instances, detail_level, output_format)

    ### For the algorithms 6 and 7, where all the stem vectors are computed, the code "chooses" what seems best for the svsprod and wechelon options, based on heuristics.

    options_0 = Options(0, 0, false, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)    # RC
    # options_1 = Options(1, 0, false, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    # options_2 = Options(2, 0, true, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_3 = Options(3, 3, true, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)     # P
    # options_4 = Options(4, 3, true, HiGHS.Optimizer, false, true, 1, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_5 = Options(5, 3, true, HiGHS.Optimizer, false, true, 2, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)     # PD
    # options_6 = Options(6, 3, true, HiGHS.Optimizer, false, true, 3, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_7 = Options(7, 0, false, HiGHS.Optimizer, false, true, 3, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, false)   # D

    options_8 = Options(8, 0, false, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)    # RC-C
    # options_9 = Options(9, 0, false, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    # options_10 = Options(10, 0, true, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_11 = Options(11, 3, true, HiGHS.Optimizer, false, true, 0, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)   # P-C
    # options_12 = Options(12, 3, true, HiGHS.Optimizer, false, true, 1, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_13 = Options(13, 3, true, HiGHS.Optimizer, false, true, 2, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)   # PD-C
    # options_14 = Options(14, 3, true, HiGHS.Optimizer, false, true, 3, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_15 = Options(15, 0, false, HiGHS.Optimizer, false, true, 3, false, false, 100000*eps(), 1000*eps(), Float64[], false, false, false) # D-C

    options_0s = Options(0, 0, false, HiGHS.Optimizer, false, true, 0, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)    # RC-S
    # options_1s = Options(1, 0, false, HiGHS.Optimizer, false, true, 0, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    # options_2s = Options(2, 0, true, HiGHS.Optimizer, false, true, 0, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_3s = Options(3, 3, true, HiGHS.Optimizer, false, true, 0, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)     # P-S
    # options_4s = Options(4, 3, true, HiGHS.Optimizer, false, true, 1, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_5s = Options(5, 3, true, HiGHS.Optimizer, false, true, 2, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)     # PD-S
    # options_6s = Options(6, 3, true, HiGHS.Optimizer, false, true, 3, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, true)
    options_7s = Options(7, 0, false, HiGHS.Optimizer, false, true, 3, false, true, 100000*eps(), 1000*eps(), Float64[], false, false, false)   # D-S


    DataFrames_times = DataFrame(Problems = Any[], RC = Float64[], RC_C = Float64[], ratio_RC_RC_C = Float64[],
                                    P = Float64[], ratio_RC_P = Float64[], P_C = Float64[], ratio_RC_P_C = Float64[], 
                                    PD = Float64[], ratio_RC_PD = Float64[], PD_C = Float64[], ratio_RC_PD_C = Float64[], 
                                    D = Float64[], ratio_RC_D = Float64[], D_C = Float64[], ratio_RC_D_C = Float64[])

    DataFrames_times_sym = DataFrame(Problems = Any[], RC = Float64[], RC_C = Float64[], ratio_RC_RC_C = Float64[],
                                    P = Float64[], ratio_RC_P = Float64[], P_C = Float64[], ratio_RC_P_C = Float64[], 
                                    PD = Float64[], ratio_RC_PD = Float64[], PD_C = Float64[], ratio_RC_PD_C = Float64[], 
                                    D = Float64[], ratio_RC_D = Float64[], D_C = Float64[], ratio_RC_D_C = Float64[],
                                    RC_S = Float64[], ratio_RC_RC_S = Float64[], P_S = Float64[], ratio_RC_P_S = Float64[], 
                                    PD_S = Float64[], ratio_RC_PD_S = Float64[], D_S = Float64[], ratio_RC_D_S = Float64[])

    DataFrames_tableA2 = DataFrame(Problems = Any[], RC_C = Float64[], ratio_RC_RC_C = Float64[], P_C = Float64[], ratio_P_P_C = Float64[], ratio_RC_P_C = Float64[], 
                                    PD_C = Float64[], ratio_PD_PD_C = Float64[], ratio_RC_PD_C = Float64[], D_C = Float64[], ratio_D_D_C = Float64[], ratio_RC_D_C = Float64[])

    DataFrames_table72 = DataFrame(Problems = Any[], n = Int[], p = Int[], Max_Circuits = Int[], Sym_stems = Int[], Asym_stems = Int[], Aug_stems = Int[], Aug_stems_bound = Int[], Chambers = Int[], Chambers_bound = Int[])

    DataFrames_tableA3 = DataFrame(Problems = Any[], 
                                    RC = Float64[], RC_C = Float64[], RC_S = Float64[], ratio_RC_RC_C = Float64[], ratio_RC_RC_S = Float64[], ratio_RC_C_RC_S = Float64[],
                                    P = Float64[], P_C = Float64[], P_S = Float64[], ratio_P_PC = Float64[], ratio_P_P_S = Float64[], ratio_P_C_P_S = Float64[],
                                    PD = Float64[], PD_C = Float64[], PD_S = Float64[], ratio_PD_PD_C = Float64[], ratio_PD_PD_S = Float64[], ratio_PD_C_PD_S = Float64[],
                                    D = Float64[], D_C = Float64[], D_S = Float64[], ratio_D_D_C = Float64[], ratio_D_D_S = Float64[], ratio_D_C_D_S = Float64[])

    N = length(list_instances)
    Nsym = 0

    for DF_index in eachindex(list_instances)

        name = list_instances[DF_index]

        (matrice, sym) = name()
        if sym
            Nsym += 1
        end
        # if name in [list_perm ; list_threshold ; list_resonance ; list_crosspoly ; list_demicube]
        #     (matrice, sym) = name()    # retrieve data, by adding zeros for the experiments below
        # else
        #     (matrice, sym) = name()         # retrieve data
        # end

        # if name[1:4] == "thre" || name[1:4] == "reso" || name[1:4] == "demi" || name[1:4] == "cros"
        #     fullname = "linear_data/" * name * ".txt"
        #     matrice = readdlm(fullname)
        #     n, p = size(matrice)
        #     matrice = [matrice ; zeros(Int,1,p)]
        # else
        #     fullname = "affine_data/" * name * ".txt"
        #     matrice = readdlm(fullname)
        # end

        # if name[1:4] == "thre" || name[1:4] == "reso" || name[1:4] == "demi" || name[1:4] == "cros" || name[1:4] == "perm"
        #     sym = true
        # else
        #     sym = false
        # end

        println(name,"\n") # prints a function name 

        nplus, p = size(matrice) # here all the matrices are with a right-hand side \tau

        if true
            info_0 = isf(matrice, options_0)
            count_0 = 1

            time_0, FLP_0, ILP_0, time_LP_0, avg_LP_0, prop_LP_0, syms_0, asyms_0, dupli_syms_0, dupli_asyms_0, time_sv_0, prop_sv_0, checks_0, detect_ratio_0, time_cover_0, avg_cover_0, prop_cover_0 = isf_benchmark_values(info_0, options_0)

            while count_0 < 3
                count_0 += 1
                info_0 = isf(matrice, options_0)
                time_0       += info_0.cput_total
                time_LP_0    += info_0.cput_lp
                prop_LP_0    += (info_0.cput_lp / info_0.cput_total)
                time_sv_0    += info_0.cput_sv
                prop_sv_0    += (info_0.cput_sv / info_0.cput_total)
                time_cover_0 += info_0.cput_cover
                prop_cover_0 += (info_0.cput_cover / info_0.cput_total)
            end
            time_0       /= count_0
            time_LP_0    /= count_0
            prop_LP_0    /= count_0
            time_sv_0    /= count_0
            prop_sv_0    /= count_0
            time_cover_0 /= count_0
            prop_cover_0 /= count_0
        end

        ##################################################
        ##################################################

        if true
            info_3 = isf(matrice, options_3)
            count_3 = 1
            
            time_3, FLP_3, ILP_3, time_LP_3, avg_LP_3, prop_LP_3, syms_3, asyms_3, dupli_syms_3, dupli_asyms_3, time_sv_3, prop_sv_3, checks_3, detect_ratio_3, time_cover_3, avg_cover_3, prop_cover_3 = isf_benchmark_values(info_3, options_3)
            
            while count_3 < 3
                count_3 += 1
                info_3 = isf(matrice, options_3)
                time_3       += info_3.cput_total
                time_LP_3    += info_3.cput_lp
                prop_LP_3    += (info_3.cput_lp / info_3.cput_total)
                time_sv_3    += info_3.cput_sv
                prop_sv_3    += (info_3.cput_sv / info_3.cput_total)
                time_cover_3 += info_3.cput_cover
                prop_cover_3 += (info_3.cput_cover / info_3.cput_total)
            end
            time_3       /= count_3
            time_LP_3    /= count_3
            prop_LP_3    /= count_3
            time_sv_3    /= count_3
            prop_sv_3    /= count_3
            time_cover_3 /= count_3
            prop_cover_3 /= count_3
        end
        
        ##################################################
        ##################################################

        if true
            info_5 = isf(matrice, options_5)
            count_5 = 1
            
            time_5, FLP_5, ILP_5, time_LP_5, avg_LP_5, prop_LP_5, syms_5, asyms_5, dupli_syms_5, dupli_asyms_5, time_sv_5, prop_sv_5, checks_5, detect_ratio_5, time_cover_5, avg_cover_5, prop_cover_5 = isf_benchmark_values(info_5, options_5)
            
            while count_5 < 3
                count_5 += 1
                info_5 = isf(matrice, options_5)
                time_5       += info_5.cput_total
                time_LP_5    += info_5.cput_lp
                prop_LP_5    += (info_5.cput_lp / info_5.cput_total)
                time_sv_5    += info_5.cput_sv
                prop_sv_5    += (info_5.cput_sv / info_5.cput_total)
                time_cover_5 += info_5.cput_cover
                prop_cover_5 += (info_5.cput_cover / info_5.cput_total)
            end
            time_5       /= count_5
            time_LP_5    /= count_5
            prop_LP_5    /= count_5
            time_sv_5    /= count_5
            prop_sv_5    /= count_5
            time_cover_5 /= count_5
            prop_cover_5 /= count_5
        end

        ##################################################
        ##################################################

        if true
            if name == gen_resonance_6
                count_7 = 50
                info_7 = isf_get_info()
                time_7, FLP_7, ILP_7, time_LP_7, avg_LP_7, prop_LP_7, syms_7, asyms_7, dupli_syms_7, dupli_asyms_7, time_sv_7, prop_sv_7, checks_7, detect_ratio_7, time_cover_7, avg_cover_7, prop_cover_7 = Inf, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
            else
                info_7 = isf(matrice, options_7)
                count_7 = 1
            
                time_7, FLP_7, ILP_7, time_LP_7, avg_LP_7, prop_LP_7, syms_7, asyms_7, dupli_syms_7, dupli_asyms_7, time_sv_7, prop_sv_7, checks_7, detect_ratio_7, time_cover_7, avg_cover_7, prop_cover_7 = isf_benchmark_values(info_7, options_7)
            end
            
            while count_7 < 3
                count_7 += 1
                info_7 = isf(matrice, options_7)
                time_7       += info_7.cput_total
                time_LP_7    += info_7.cput_lp
                prop_LP_7    += (info_7.cput_lp / info_7.cput_total)
                time_sv_7    += info_7.cput_sv
                prop_sv_7    += (info_7.cput_sv / info_7.cput_total)
                time_cover_7 += info_7.cput_cover
                prop_cover_7 += (info_7.cput_cover / info_7.cput_total)
            end
            time_7       /= count_7
            time_LP_7    /= count_7
            prop_LP_7    /= count_7
            time_sv_7    /= count_7
            prop_sv_7    /= count_7
            time_cover_7 /= count_7
            prop_cover_7 /= count_7
        end

        ##################################################
        ##################################################

        if true
            info_8 = isf(matrice, options_8)
            count_8 = 1
            
            time_8, FLP_8, ILP_8, time_LP_8, avg_LP_8, prop_LP_8, syms_8, asyms_8, dupli_syms_8, dupli_asyms_8, time_sv_8, prop_sv_8, checks_8, detect_ratio_8, time_cover_8, avg_cover_8, prop_cover_8 = isf_benchmark_values(info_8, options_8)
            
            while count_8 < 3
                count_8 += 1
                info_8 = isf(matrice, options_8)
                time_8       += info_8.cput_total
                time_LP_8    += info_8.cput_lp
                prop_LP_8    += (info_8.cput_lp / info_8.cput_total)
                time_sv_8    += info_8.cput_sv
                prop_sv_8    += (info_8.cput_sv / info_8.cput_total)
                time_cover_8 += info_8.cput_cover
                prop_cover_8 += (info_8.cput_cover / info_8.cput_total)
            end
            time_8       /= count_8
            time_LP_8    /= count_8
            prop_LP_8    /= count_8
            time_sv_8    /= count_8
            prop_sv_8    /= count_8
            time_cover_8 /= count_8
            prop_cover_8 /= count_8
        end

        ##################################################
        ##################################################

        if true
            info_11 = isf(matrice, options_11)
            count_11 = 1
            
            time_11, FLP_11, ILP_11, time_LP_11, avg_LP_11, prop_LP_11, syms_11, asyms_11, dupli_syms_11, dupli_asyms_11, time_sv_11, prop_sv_11, checks_11, detect_ratio_11, time_cover_11, avg_cover_11, prop_cover_11 = isf_benchmark_values(info_11, options_11)
            
            while count_11 < 3
                count_11 += 1
                info_11 = isf(matrice, options_11)
                time_11       += info_11.cput_total
                time_LP_11    += info_11.cput_lp
                prop_LP_11    += (info_11.cput_lp / info_11.cput_total)
                time_sv_11    += info_11.cput_sv
                prop_sv_11    += (info_11.cput_sv / info_11.cput_total)
                time_cover_11 += info_11.cput_cover
                prop_cover_11 += (info_11.cput_cover / info_11.cput_total)
            end
            time_11       /= count_11
            time_LP_11    /= count_11
            prop_LP_11    /= count_11
            time_sv_11    /= count_11
            prop_sv_11    /= count_11
            time_cover_11 /= count_11
            prop_cover_11 /= count_11
        end

        ##################################################
        ##################################################

        if true
            info_13 = isf(matrice, options_13)
            count_13 = 1
            
            time_13, FLP_13, ILP_13, time_LP_13, avg_LP_13, prop_LP_13, syms_13, asyms_13, dupli_syms_13, dupli_asyms_13, time_sv_13, prop_sv_13, checks_13, detect_ratio_13, time_cover_13, avg_cover_13, prop_cover_13 = isf_benchmark_values(info_13, options_13)
            
            while count_13 < 3
                count_13 += 1
                info_13 = isf(matrice, options_13)
                time_13       += info_13.cput_total
                time_LP_13    += info_13.cput_lp
                prop_LP_13    += (info_13.cput_lp / info_13.cput_total)
                time_sv_13    += info_13.cput_sv
                prop_sv_13    += (info_13.cput_sv / info_13.cput_total)
                time_cover_13 += info_13.cput_cover
                prop_cover_13 += (info_13.cput_cover / info_13.cput_total)
            end
            time_13       /= count_13
            time_LP_13    /= count_13
            prop_LP_13    /= count_13
            time_sv_13    /= count_13
            prop_sv_13    /= count_13
            time_cover_13 /= count_13
            prop_cover_13 /= count_13
        end

        ##################################################
        ##################################################

        if true
            if name == gen_resonance_6
                count_15 = 50
                info_15 = isf_get_info()
                time_15, FLP_15, ILP_15, time_LP_15, avg_LP_15, prop_LP_15, syms_15, asyms_15, dupli_syms_15, dupli_asyms_15, time_sv_15, prop_sv_15, checks_15, detect_ratio_15, time_cover_15, avg_cover_15, prop_cover_15 = Inf, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
            else
                info_15 = isf(matrice, options_15)
                count_15 = 1
                
                time_15, FLP_15, ILP_15, time_LP_15, avg_LP_15, prop_LP_15, syms_15, asyms_15, dupli_syms_15, dupli_asyms_15, time_sv_15, prop_sv_15, checks_15, detect_ratio_15, time_cover_15, avg_cover_15, prop_cover_15 = isf_benchmark_values(info_15, options_15)
            end
            
            while count_15 < 3
                count_15 += 1
                info_15 = isf(matrice, options_15)
                time_15       += info_15.cput_total
                time_LP_15    += info_15.cput_lp
                prop_LP_15    += (info_15.cput_lp / info_15.cput_total)
                time_sv_15    += info_15.cput_sv
                prop_sv_15    += (info_15.cput_sv / info_15.cput_total)
                time_cover_15 += info_15.cput_cover
                prop_cover_15 += (info_15.cput_cover / info_15.cput_total)
            end
            time_15       /= count_15
            time_LP_15    /= count_15
            prop_LP_15    /= count_15
            time_sv_15    /= count_15
            prop_sv_15    /= count_15
            time_cover_15 /= count_15
            prop_cover_15 /= count_15
        end

        if sym
            # to get the correct data
            matrice = matrice[1:(nplus-1),:] # remove the last line that is useless (centering for the perm and line of zeros for the others)

            if true
                info_0s = isf(matrice, options_0s)
                count_0s = 1

                time_0s, FLP_0s, ILP_0s, time_LP_0s, avg_LP_0s, prop_LP_0s, syms_0s, asyms_0s, dupli_syms_0s, dupli_asyms_0s, time_sv_0s, prop_sv_0s, checks_0s, detect_ratio_0s, time_cover_0s, avg_cover_0s, prop_cover_0s = isf_benchmark_values(info_0s, options_0s)

                while count_0s < 3
                    count_0s += 1
                    info_0s = isf(matrice, options_0s)
                    time_0s       += info_0s.cput_total
                    time_LP_0s    += info_0s.cput_lp
                    prop_LP_0s    += (info_0s.cput_lp / info_0s.cput_total)
                    time_sv_0s    += info_0s.cput_sv
                    prop_sv_0s    += (info_0s.cput_sv / info_0s.cput_total)
                    time_cover_0s += info_0s.cput_cover
                    prop_cover_0s += (info_0s.cput_cover / info_0s.cput_total)
                end
                time_0s       /= count_0s
                time_LP_0s    /= count_0s
                prop_LP_0s    /= count_0s
                time_sv_0s    /= count_0s
                prop_sv_0s    /= count_0s
                time_cover_0s /= count_0s
                prop_cover_0s /= count_0s
            end

            ##################################################
            ##################################################

            if true
                info_3s = isf(matrice, options_3s)
                count_3s = 1
                
                time_3s, FLP_3s, ILP_3s, time_LP_3s, avg_LP_3s, prop_LP_3s, syms_3s, asyms_3s, dupli_syms_3s, dupli_asyms_3s, time_sv_3s, prop_sv_3s, checks_3s, detect_ratio_3s, time_cover_3s, avg_cover_3s, prop_cover_3s = isf_benchmark_values(info_3s, options_3s)
                
                while count_3s < 3
                    count_3s += 1
                    info_3s = isf(matrice, options_3s)
                    time_3s       += info_3s.cput_total
                    time_LP_3s    += info_3s.cput_lp
                    prop_LP_3s    += (info_3s.cput_lp / info_3s.cput_total)
                    time_sv_3s    += info_3s.cput_sv
                    prop_sv_3s    += (info_3s.cput_sv / info_3s.cput_total)
                    time_cover_3s += info_3s.cput_cover
                    prop_cover_3s += (info_3s.cput_cover / info_3s.cput_total)
                end
                time_3s       /= count_3s
                time_LP_3s    /= count_3s
                prop_LP_3s    /= count_3s
                time_sv_3s    /= count_3s
                prop_sv_3s    /= count_3s
                time_cover_3s /= count_3s
                prop_cover_3s /= count_3s
            end
            
            ##################################################
            ##################################################

            if true
                info_5s = isf(matrice, options_5s)
                count_5s = 1
                
                time_5s, FLP_5s, ILP_5s, time_LP_5s, avg_LP_5s, prop_LP_5s, syms_5s, asyms_5s, dupli_syms_5s, dupli_asyms_5s, time_sv_5s, prop_sv_5s, checks_5s, detect_ratio_5s, time_cover_5s, avg_cover_5s, prop_cover_5s = isf_benchmark_values(info_5s, options_5s)
                
                while count_5s < 3
                    count_5s += 1
                    info_5s = isf(matrice, options_5s)
                    time_5s       += info_5s.cput_total
                    time_LP_5s    += info_5s.cput_lp
                    prop_LP_5s    += (info_5s.cput_lp / info_5s.cput_total)
                    time_sv_5s    += info_5s.cput_sv
                    prop_sv_5s    += (info_5s.cput_sv / info_5s.cput_total)
                    time_cover_5s += info_5s.cput_cover
                    prop_cover_5s += (info_5s.cput_cover / info_5s.cput_total)
                end
                time_5s       /= count_5s
                time_LP_5s    /= count_5s
                prop_LP_5s    /= count_5s
                time_sv_5s    /= count_5s
                prop_sv_5s    /= count_5s
                time_cover_5s /= count_5s
                prop_cover_5s /= count_5s
            end

            ##################################################
            ##################################################

            if true
                if name == gen_resonance_6
                    count_7s = 50
                    info_7s = isf_get_info()
                    time_7s, FLP_7s, ILP_7s, time_LP_7s, avg_LP_7s, prop_LP_7s, syms_7s, asyms_7s, dupli_syms_7s, dupli_asyms_7s, time_sv_7s, prop_sv_7s, checks_7s, detect_ratio_7s, time_cover_7s, avg_cover_7s, prop_cover_7s = Inf, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
                else
                    info_7s = isf(matrice, options_7s)
                    count_7s = 1
                    
                    time_7s, FLP_7s, ILP_7s, time_LP_7s, avg_LP_7s, prop_LP_7s, syms_7s, asyms_7s, dupli_syms_7s, dupli_asyms_7s, time_sv_7s, prop_sv_7s, checks_7s, detect_ratio_7s, time_cover_7s, avg_cover_7s, prop_cover_7s = isf_benchmark_values(info_7s, options_7s)
                end
                
                while count_7s < 3
                    count_7s += 1
                    info_7s = isf(matrice, options_7s)
                    time_7s       += info_7s.cput_total
                    time_LP_7s    += info_7s.cput_lp
                    prop_LP_7s    += (info_7s.cput_lp / info_7s.cput_total)
                    time_sv_7s    += info_7s.cput_sv
                    prop_sv_7s    += (info_7s.cput_sv / info_7s.cput_total)
                    time_cover_7s += info_7s.cput_cover
                    prop_cover_7s += (info_7s.cput_cover / info_7s.cput_total)
                end
                time_7s       /= count_7s
                time_LP_7s    /= count_7s
                prop_LP_7s    /= count_7s
                time_sv_7s    /= count_7s
                prop_sv_7s    /= count_7s
                time_cover_7s /= count_7s
                prop_cover_7s /= count_7s
            end
        end

        ##################################################

        if sym == false

            push!(DataFrames_times, [name, time_0, time_8, time_0/time_8, time_3, time_0/time_3, time_11, time_0/time_11, 
                                    time_5, time_0/time_5, time_13, time_0/time_13, time_7, time_0/time_7, time_15, time_0/time_15])

            push!(DataFrames_tableA2, [name, time_8, time_0/time_8, time_11, time_3/time_11, time_0/time_11, time_13, time_5/time_13, time_0/time_13, time_15, time_7/time_15, time_0/time_15])
            push!(DataFrames_table72, [name, nplus-1, p, binomial(p, nplus), info_7.nb_stems_sym, info_7.nb_stems_asym, info_15.nb_stems_asym, binomial(p, nplus+1), info_0.ns, isf_noncentral_max(p, nplus-1)])

        elseif sym == true
            push!(DataFrames_times_sym, [name, time_0, time_8, time_0/time_8, time_3, time_0/time_3, time_11, time_0/time_11, 
                                        time_5, time_0/time_5, time_13, time_0/time_13, time_7, time_0/time_7, time_15, time_0/time_15,
                                        time_0s, time_0/time_0s, time_3s, time_0/time_3s, time_5s, time_0/time_5s, time_7s, time_0/time_7s])
            
            push!(DataFrames_tableA2, [name, time_8, time_0/time_8, time_11, time_3/time_11, time_0/time_11, time_13, time_5/time_13, time_0/time_13, time_15, time_7/time_15, time_0/time_15])
            push!(DataFrames_table72, [name, nplus-1, p, binomial(p, nplus), info_7.nb_stems_sym, info_7.nb_stems_asym, info_15.nb_stems_asym, binomial(p, nplus), info_0.ns, isf_central_max(p, nplus-1)])
            push!(DataFrames_tableA3, [name, time_0, time_8, time_0s, time_0/time_8, time_0/time_0s, time_8/time_0s, time_3, time_11, time_3s, time_3/time_11, time_3/time_3s, time_11/time_3s,
                                        time_5, time_13, time_5s, time_5/time_13, time_5/time_5s, time_13/time_5s, time_7, time_15, time_7s, time_7/time_15, time_7/time_7s, time_15/time_7s])
        end

    end

    DataFrames_tableA1 = [DataFrames_times[:,[1,2,5,6,9,10,13,14]] ; DataFrames_times_sym[:,[1,2,5,6,9,10,13,14]]]

    mean_RC_P_A1 = mean(DataFrames_tableA1[:, 4])
    median_RC_P_A1 = median(DataFrames_tableA1[:, 4])
    mean_RC_PD_A1 = mean(DataFrames_tableA1[:, 6])
    median_RC_PD_A1 = median(DataFrames_tableA1[:, 6])
    mean_RC_D_A1 = mean(DataFrames_tableA1[:, 8])
    median_RC_D_A1 = median(DataFrames_tableA1[:, 8])

    # push!(DataFrames_tableA1, ["Mean", "", "", conv_nb_fig(mean_RC_P_A1), "", conv_nb_fig(mean_RC_PD_A1), "", conv_nb_fig(mean_RC_D_A1)], promote=true)
    # push!(DataFrames_tableA1, ["Median", "", "", conv_nb_fig(median_RC_P_A1), "", conv_nb_fig(median_RC_PD_A1), "", conv_nb_fig(median_RC_D_A1)], promote=true)

    push!(DataFrames_tableA1, ["Mean", "", "", mean_RC_P_A1, "", mean_RC_PD_A1, "", mean_RC_D_A1], promote=true)
    push!(DataFrames_tableA1, ["Median", "", "", median_RC_P_A1, "", median_RC_PD_A1, "", median_RC_D_A1], promote=true)

    # for i in 1:length(list_instances) # to put 3 numbers in the values instead of Float
    #     for j in 2:8
    #         DataFrames_tableA1[i, j] = conv_nb_fig(DataFrames_tableA1[i, j])
    #     end
    # end

    mean_RC_RC_C_A2 = mean(DataFrames_tableA2[:, 3])
    median_RC_RC_C_A2 = median(DataFrames_tableA2[:, 3])
    # meanRCC2 = mean(DataFrames_tableA2[:, 4])
    # medianRCC2 = median(DataFrames_tableA2[:, 4])

    mean_P_P_C_A2 = mean(DataFrames_tableA2[:, 5])
    median_P_P_C_A2 = median(DataFrames_tableA2[:, 5])
    mean_RC_P_C_A2 = mean(DataFrames_tableA2[:, 6])
    median_RC_P_C_A2 = median(DataFrames_tableA2[:, 6])

    mean_PD_PD_C_A2 = mean(DataFrames_tableA2[:, 8])
    median_PD_PD_C_A2 = median(DataFrames_tableA2[:, 8])
    mean_RC_PD_C_A2 = mean(DataFrames_tableA2[:, 9])
    median_RC_PD_C_A2 = median(DataFrames_tableA2[:, 9])

    mean_D_D_C_A2 = mean(DataFrames_tableA2[:, 11])
    median_D_D_C_A2 = median(DataFrames_tableA2[:, 11])
    mean_RC_D_C_A2 = mean(DataFrames_tableA2[:, 12])
    median_RC_D_C_A2 = median(DataFrames_tableA2[:, 12])

    # push!(DataFrames_tableA2, ["Mean", "", conv_nb_fig(mean_RC_RC_C_A2), conv_nb_fig(meanRCC2_A2), "", conv_nb_fig(mean_P_PC_A2), conv_nb_fig(mean_RC_PC_A2), "", conv_nb_fig(mean_PD_PD_C_A2), conv_nb_fig(mean_RC_PD_C_A2), "", conv_nb_fig(mean_D_D_C_A2), conv_nb_fig(mean_RC_D_C_A2)], promote=true)
    # push!(DataFrames_tableA2, ["Median", "", conv_nb_fig(median_RC_RC_C_A2), conv_nb_fig(medianRCC2_A2), "", conv_nb_fig(median_P_PC_A2), conv_nb_fig(median_RC_PC_A2), "", conv_nb_fig(median_PD_PD_C_A2), conv_nb_fig(median_RC_PD_C_A2), "", conv_nb_fig(median_D_D_C_A2), conv_nb_fig(median_RC_D_C_A2)], promote=true)

    push!(DataFrames_tableA2, ["Mean", "", mean_RC_RC_C_A2, "", mean_P_P_C_A2, mean_RC_P_C_A2, "", mean_PD_PD_C_A2, mean_RC_PD_C_A2, "", mean_D_D_C_A2, mean_RC_D_C_A2], promote=true)
    push!(DataFrames_tableA2, ["Median", "", median_RC_RC_C_A2, "", median_P_P_C_A2, median_RC_P_C_A2, "", median_PD_PD_C_A2, median_RC_PD_C_A2, "", median_D_D_C_A2, median_RC_D_C_A2], promote=true)

    # for i in 1:length(list_instances)
    #     for j in 2:12
    #         DataFrames_tableA2[i, j] = conv_nb_fig(DataFrames_tableA2[i, j])
    #     end
    # end

    mean_RC_RC_C_A3 = mean(DataFrames_tableA3[:, 5])
    median_RC_RC_C_A3 = median(DataFrames_tableA3[:, 5])
    mean_RC_RC_S_A3 = mean(DataFrames_tableA3[:, 6])
    median_RC_RC_S_A3 = median(DataFrames_tableA3[:, 6])
    mean_RC_C_RC_S_A3 = mean(DataFrames_tableA3[:, 7])
    median_RC_C_RC_S_A3 = median(DataFrames_tableA3[:, 7])

    mean_P_P_C_A3 = mean(DataFrames_tableA3[:, 11])
    median_P_P_C_A3 = median(DataFrames_tableA3[:, 11])
    mean_P_P_S_A3 = mean(DataFrames_tableA3[:, 12])
    median_P_P_S_A3 = median(DataFrames_tableA3[:, 12])
    mean_P_C_P_S_A3 = mean(DataFrames_tableA3[:, 13])
    median_P_C_P_S_A3 = median(DataFrames_tableA3[:, 13])

    mean_PD_PD_C_A3 = mean(DataFrames_tableA3[:, 17])
    median_PD_PD_C_A3 = median(DataFrames_tableA3[:, 17])
    mean_PD_PD_S_A3 = mean(DataFrames_tableA3[:, 18])
    median_PD_PD_S_A3 = median(DataFrames_tableA3[:, 18])
    mean_PD_C_PD_S_A3 = mean(DataFrames_tableA3[:, 19])
    median_PD_C_PD_S_A3 = median(DataFrames_tableA3[:, 19])

    mean_D_D_C_A3 = mean(DataFrames_tableA3[:, 23])
    median_D_D_C_A3 = median(DataFrames_tableA3[:, 23])
    mean_D_D_S_A3 = mean(DataFrames_tableA3[:, 24])
    median_D_D_S_A3 = median(DataFrames_tableA3[:, 24])
    mean_D_C_D_S_A3 = mean(DataFrames_tableA3[:, 25])
    median_D_C_D_S_A3 = median(DataFrames_tableA3[:, 25])

    # push!(DataFrames_tableA3, ["Mean", "", "", conv_nb_fig(meanRCC3_A3), "", conv_nb_fig(meanRCS_A3), "", conv_nb_fig(meanRCP_A3), "", conv_nb_fig(meanRCPC_A3), "", conv_nb_fig(meanRCPS_A3), "", conv_nb_fig(meanRCPD_A3), "", conv_nb_fig(meanRCPDC_A3), "", conv_nb_fig(meanRCPDS_A3), "", conv_nb_fig(meanRCD_A3), "", conv_nb_fig(meanRCDC_A3), "", conv_nb_fig(meanRCDS_A3)], promote=true)
    # push!(DataFrames_tableA3, ["Median", "", "", conv_nb_fig(medianRCC3_A3), "", conv_nb_fig(medianRCS_A3), "", conv_nb_fig(medianRCP_A3), "", conv_nb_fig(medianRCPC_A3), "", conv_nb_fig(medianRCPS_A3), "", conv_nb_fig(medianRCPD_A3), "", conv_nb_fig(medianRCPDC_A3), "", conv_nb_fig(medianRCPDS_A3), "", conv_nb_fig(medianRCD_A3), "", conv_nb_fig(medianRCDC_A3), "", conv_nb_fig(medianRCDS_A3)], promote=true)

    push!(DataFrames_tableA3, ["Mean", "", "", "", mean_RC_RC_C_A3, mean_RC_RC_S_A3, mean_RC_C_RC_S_A3, "", "", "", mean_P_P_C_A3, mean_P_P_S_A3, mean_P_C_P_S_A3, "", "", "", mean_PD_PD_C_A3, mean_PD_PD_S_A3, mean_PD_C_PD_S_A3 , "", "", "", mean_D_D_C_A3, mean_D_D_S_A3, mean_D_C_D_S_A3], promote=true)
    push!(DataFrames_tableA3, ["Median", "", "", "", median_RC_RC_C_A3, median_RC_RC_S_A3, median_RC_C_RC_S_A3, "", "", "", median_P_P_C_A3, median_P_P_S_A3, median_P_C_P_S_A3, "", "", "", median_PD_PD_C_A3, median_PD_PD_S_A3, median_PD_C_PD_S_A3 , "", "", "", median_D_D_C_A3, median_D_D_S_A3, median_D_C_D_S_A3], promote=true)

    DataFrames_tableA4 = DataFrames_tableA3[:, [1,14,15,16,17,18,19,20,21,22,23,24,25]]

    # for i in 1:(size(DataFrames_tableA3,1)-2)
    #     for j in 2:25
    #         DataFrames_tableA3[i, j] = conv_nb_fig(DataFrames_tableA3[i, j])
    #     end
    # end

    # for more detailed results
    # return DataFrames_vector, DataFrames_times, DataFrames_times_sym, DataFrames_table72, DataFrames_tableA1, DataFrames_tableA2, DataFrames_tableA3
    
    PerformanceProfile_Fig71 = Float64.(Array(DataFrames_tableA1[1:N, [2,3,5,7]]))

    PerformanceProfile_Fig72_TL = Float64.(Array([DataFrames_tableA1[1:N, 2] DataFrames_tableA2[1:N,  2]]))
    PerformanceProfile_Fig72_TR = Float64.(Array([DataFrames_tableA1[1:N, 3] DataFrames_tableA2[1:N,  4]]))
    PerformanceProfile_Fig72_BL = Float64.(Array([DataFrames_tableA1[1:N, 5] DataFrames_tableA2[1:N,  7]]))
    PerformanceProfile_Fig72_BR = Float64.(Array([DataFrames_tableA1[1:N, 7] DataFrames_tableA2[1:N, 10]]))

    PerformanceProfile_Fig73 = Float64.(Array([DataFrames_tableA1[1:N, 2] DataFrames_tableA2[1:N, 7]]))

    p1  = performance_profile(PlotsBackend(), PerformanceProfile_Fig71, ["RC", "P", "PD", "D"], xlabel="", ylabel="", legend=:bottomright)
    p2  = performance_profile(PlotsBackend(), PerformanceProfile_Fig72_TL, ["RC", "RC_C"], xlabel="", ylabel="", legend=:bottomright)
    p3  = performance_profile(PlotsBackend(), PerformanceProfile_Fig72_TR, ["P", "P_C"], xlabel="", ylabel="", legend=:bottomright)
    p4  = performance_profile(PlotsBackend(), PerformanceProfile_Fig72_BL, ["PD", "PD_C"], xlabel="", ylabel="", legend=:bottomright)
    p5  = performance_profile(PlotsBackend(), PerformanceProfile_Fig72_BR, ["D", "D_C"], xlabel="", ylabel="", legend=:bottomright)
    p6  = performance_profile(PlotsBackend(), PerformanceProfile_Fig73, ["RC", "PD_C"], xlabel="", ylabel="", legend=:bottomright)

    if detail_level == "not_detailed"
        layout1 = @layout [
                a{0.33w}  [b c; d e]  f{0.33w}
            ]

        plot_not_detailed = plot(p1, p2, p3, p4, p5, p6, layout=layout1, size = (1500, 400), plot_title="Left: Figure 7.1. Middle: Figure 7.2. Right: Figure 7.3.")
        display(plot_not_detailed)
    end

    if detail_level == "detailed"

        layout_all = @layout[
                       a b c f
                       _ d e _
                       g h k l
                       i j m n
                   ]
        if output_format == "ascii"
            ascii_table(DataFrames_table72)
            println()
            ascii_table(DataFrames_tableA1)
            println()
            ascii_table(DataFrames_tableA2)
            println()
            ascii_table(DataFrames_tableA3[:, [1,2,3,4,5,6,7,8,9,10,11,12,13]])
            println()
            ascii_table(DataFrames_tableA4)
        else # "DF"
            rounded_formatter = (v, i, j) -> v isa AbstractFloat ? @sprintf("%.3f", v) : v
            show(DataFrames_table72, allrows=true, allcols=true, formatters=rounded_formatter)
            show(DataFrames_tableA1, allrows=true, allcols=true, formatters=rounded_formatter)
            show(DataFrames_tableA2, allrows=true, allcols=true, formatters=rounded_formatter)
            show(DataFrames_tableA3[:, [1,2,3,4,5,6,7,8,9,10,11,12,13]], allrows=true, allcols=true, formatters=rounded_formatter)
            show(DataFrames_tableA4, allrows=true, allcols=true, formatters=rounded_formatter)
        end

        PerformanceProfile_Fig74_TL = Float64.(Array([DataFrames_tableA3[1:Nsym,  2] DataFrames_tableA3[1:Nsym,  4]]))
        PerformanceProfile_Fig74_TR = Float64.(Array([DataFrames_tableA3[1:Nsym,  8] DataFrames_tableA3[1:Nsym, 10]]))
        PerformanceProfile_Fig74_BL = Float64.(Array([DataFrames_tableA3[1:Nsym, 14] DataFrames_tableA3[1:Nsym, 16]]))
        PerformanceProfile_Fig74_BR = Float64.(Array([DataFrames_tableA3[1:Nsym, 20] DataFrames_tableA3[1:Nsym, 22]]))

        PerformanceProfile_Fig75_TL = Float64.(Array([DataFrames_tableA3[1:Nsym,  3] DataFrames_tableA3[1:Nsym,  4]]))
        PerformanceProfile_Fig75_TR = Float64.(Array([DataFrames_tableA3[1:Nsym,  9] DataFrames_tableA3[1:Nsym, 10]]))
        PerformanceProfile_Fig75_BL = Float64.(Array([DataFrames_tableA3[1:Nsym, 15] DataFrames_tableA3[1:Nsym, 16]]))
        PerformanceProfile_Fig75_BR = Float64.(Array([DataFrames_tableA3[1:Nsym, 21] DataFrames_tableA3[1:Nsym, 22]]))

        p7  = performance_profile(PlotsBackend(), PerformanceProfile_Fig74_TL, ["RC", "RC_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.4, RC vs RC_S"
        p8  = performance_profile(PlotsBackend(), PerformanceProfile_Fig74_TR, ["P", "P_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.4, P vs P_S"
        p9  = performance_profile(PlotsBackend(), PerformanceProfile_Fig74_BL, ["PD", "PD_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.4, PD vs PD_S"
        p10 = performance_profile(PlotsBackend(), PerformanceProfile_Fig74_BR, ["D", "D_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.4, D vs D_S"
        p11 = performance_profile(PlotsBackend(), PerformanceProfile_Fig75_TL, ["RC_C", "RC_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.5, RC_C vs RC_S"
        p12 = performance_profile(PlotsBackend(), PerformanceProfile_Fig75_TR, ["P_C", "P_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.5, P_C vs P_S"
        p13 = performance_profile(PlotsBackend(), PerformanceProfile_Fig75_BL, ["PD_C", "PD_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.5, PD_C vs PD_S"
        p14 = performance_profile(PlotsBackend(), PerformanceProfile_Fig75_BR, ["D_C", "D_S"], xlabel="", ylabel="", legend=:bottomright) #, title="Figure 7.5, D_C vs D_S"

        plot_detailed = plot(p1, p2, p3, p6, p4, p5, p7, p8, p11, p12, p9, p10, p13, p14, layout=layout_all, size = (1500, 800), plot_title="Top left: Figure 7.1. Top middle: Figure 7.2. Top right: Figure 7.3. Bottom left: Figure 7.4. Bottom right: Figure 7.5.") # order is due to ordering rules
        display(plot_detailed)
    end
    
    return DataFrames_table72, DataFrames_tableA1, DataFrames_tableA2, DataFrames_tableA3[:, [1,2,3,4,5,6,7,8,9,10,11,12,13]], DataFrames_tableA4
end
