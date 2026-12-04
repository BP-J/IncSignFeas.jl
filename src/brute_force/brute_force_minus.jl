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
 
# b = brute_force_minus(b)

# Updates the binary vector:
# decreases '1' from b binarywise; note that the first bit is the
# less significant one. It returns [] if b = 0

"""
brute_force_minus(b)

Manual update of a binary vector coding a sign vector.
Returns the binary after `b` in the corresponding order. 
"""
function brute_force_minus(binary)

    # returns 0 if b == 0
    if all(binary .== 0)
        binary = []
        return binary
    end

    # decrease 1

    n = length(binary)
    for i in 1:n
        if binary[i] == 0
            binary[i] = 1
        else
            binary[i] = 0
            break
        end
    end

    return binary
end