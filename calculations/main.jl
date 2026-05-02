using Unitful, PhysicalConstants.CODATA2018

function problem1()
    λ = 0.772
    x = [1,5,10,15]
    χ_sommer = @. (1 + (x/(12^(2/3)))^λ)^(-3/λ)

    println("Question 1, Sommerfeld")
    for i in χ_sommer
        print(round(i, sigdigits=3), ",")
    end

    χ_moliere = @. 0.35exp(-0.3x) + 0.55exp(-1.2x) + 0.10exp(-6.0x)
    
    println("\n\nQuestion 1, Moliere")
    for i in χ_moliere
        print(round(i, sigdigits=3), ",")
    end
    println()
end

function problem2()
    # Masses in atomic mass units (amu)
    e_m = 9.1093837139e-31 / 1.6605402e-27  # electron mass in amu
    si_m = 28.0855    # silicon mass in amu
    cu_m = 63.546     # copper mass in amu

    println("Electron mass (amu): $e_m")
    println("Silicon mass (amu):  $si_m")
    println("Copper mass (amu):   $cu_m")
    println()

    E_0 = 100.0  # incident energy in keV

    projectiles = [("Electron", e_m), ("Silicon", si_m), ("Copper", cu_m)]
    targets     = [("Electron", e_m), ("Silicon", si_m), ("Copper", cu_m)]

    println("="^60)
    println("Maximum Energy Transfer T_max (keV)")
    println("E_0 = $E_0 keV,  T_max = E_0 * 4*M1*M2 / (M1+M2)^2")
    println("="^60)
    println("Projectile   | Target       | T_max (keV)")
    println("-"^60)

    for (p_name, M1) in projectiles
        for (t_name, M2) in targets
            T_max = E_0 * 4 * M1 * M2 / (M1 + M2)^2
            println("$(rpad(p_name, 12)) | $(rpad(t_name, 12)) | $(round(T_max, digits=6))")
        end
    end

    println("="^60)
end

function problem3and4()
    println("Problem 3")
    Z_1 = 18
    M_1 = 40
    Z_2 = 28
    M_2 = 58
    E_c = 100 * M_2 / (M_1 + M_2)
    e2 = 14.4
    α = Z_1 * Z_2 * e2
    println("α: $α")
    θ = [10, 15, 45] * π / 180
    θ_c = @. θ + asin(M_1/M_2*sin(θ))

    println("θ_c")
    for i in θ_c
        print(round(i, sigdigits=5) * 180 / π, ",")
    end
    println()

    dσ_dΩ = @. (α / 4E_c)^2 * 1 / (sin(θ_c/2)^4)
    println("\ndθ/dΩ")
    for i in dσ_dΩ
        print(round(i, sigdigits=5), ",")
    end

    println("\n\nProblem 4")

    ρ = 8.9
    A = 59
    N_A = 6.022e23
    N = ρ * N_A / A * 1e-24
    println("N = $N")

    t = [10, 100] * 10

    p10 = @. dσ_dΩ[1] * t
    p45 = @. dσ_dΩ[3] * t

    println("\nP10")
    for i in p10
        print(round(i, sigdigits=5), ",")
    end

    println("\n\nP45")
    for i in p45
        print(round(i, sigdigits=5), ",")
    end

end

function problem5()
    # He, C, Si, Ar and Xe
    Z = [2,6,28,40,131]
    m = [4,12,28,40,131]
    v0 = 2.2e8 # cm/s
    v = @. v0*Z^(2/3)
    println("\nProblem 5\n Stripping velocities:\n")
    for i in v
        print(round(i, sigdigits=5), ",")
    end

    ZsZ = @. 1 - exp(-0.92 * v / v)
    println("")
    for i in ZsZ
        print(round(i, sigdigits=5), ",")
    end
end

function problem6()
    println("Problem 6")
    I = 1e-3
    t = 600
    e = 1.602e-19 
    Q = I*t
    N = Q/e
    A = 200
    Φ = N/A
    println("Problem 6. Part 1.")
    println(Φ)
# SRIM As (100 keV) into Si - Concentration at Average Range (714.9 Å)
# Units: distribution is (Atoms/cm³)/(Atoms/cm²), multiply by dose to get Atoms/cm³

# ── 1. Raw SRIM data ──────────────────────────────────────────────────────────
# Depth in Angstroms, As distribution in (atoms/cm³)/(atoms/cm²)
depth_A = [
    150.100, 300.100, 450.100, 600.100, 750.100, 900.100,
    1050.10, 1200.10, 1350.10, 1500.10, 1650.10, 1800.10,
    1950.10, 2100.10, 2250.10, 2400.10, 2550.10, 2700.10,
    2850.10, 3000.10, 3150.10, 3300.10, 3450.10, 3600.10,
    3750.10, 3900.10, 4050.10, 4200.10, 4350.10, 4500.10,
    4650.10, 4800.10, 4950.10, 5100.10, 5250.10, 5400.10,
    5550.10, 5700.10, 5850.10, 6000.10, 6150.10, 6300.10,
    6450.10, 6600.10, 6750.10, 6900.10, 7050.10, 7200.10,
    7350.10, 7500.10, 7650.10, 7800.10, 7950.10, 8100.10,
    8250.10, 8400.10, 8550.10, 8700.10, 8850.10, 9000.10,
    9150.10, 9300.10, 9450.10, 9600.10, 9750.10, 9900.10,
    10050.1, 10200.1, 10350.1, 10500.1, 10650.1, 10800.1,
    10950.1, 11100.1, 11250.1, 11400.1, 11550.1, 11700.1,
    11850.1, 12000.1, 12150.1, 12300.1, 12450.1, 12600.1,
    12750.1, 12900.1, 13050.1, 13200.1, 13350.1, 13500.1,
    13650.1, 13800.1, 13950.1, 14100.1, 14250.1, 14400.1,
    14550.1, 14700.1, 14850.1, 15000.1
]

as_dist = [
    0.0000e+00, 0.0000e+00, 0.0000e+00, 6.6667e+01, 2.6667e+02, 2.0000e+02,
    9.3334e+02, 1.3333e+03, 3.1334e+03, 4.5334e+03, 6.0001e+03, 9.0001e+03,
    1.2267e+04, 1.5200e+04, 1.7867e+04, 2.2667e+04, 2.7934e+04, 3.1867e+04,
    3.6467e+04, 4.0667e+04, 4.6934e+04, 5.5600e+04, 6.2334e+04, 6.6400e+04,
    6.6600e+04, 7.8000e+04, 8.5067e+04, 9.1934e+04, 9.6534e+04, 1.0187e+05,
    1.0733e+05, 1.1060e+05, 1.2313e+05, 1.2253e+05, 1.3053e+05, 1.3260e+05,
    1.4047e+05, 1.4160e+05, 1.4260e+05, 1.5000e+05, 1.5507e+05, 1.4947e+05,
    1.6100e+05, 1.5647e+05, 1.5360e+05, 1.4880e+05, 1.5140e+05, 1.4900e+05,
    1.4967e+05, 1.5447e+05, 1.4987e+05, 1.4693e+05, 1.4193e+05, 1.3913e+05,
    1.3453e+05, 1.3627e+05, 1.2993e+05, 1.1833e+05, 1.1580e+05, 1.1407e+05,
    1.0940e+05, 1.0607e+05, 9.7067e+04, 9.1200e+04, 8.5934e+04, 8.4800e+04,
    7.8467e+04, 7.4200e+04, 6.3534e+04, 6.6534e+04, 6.3067e+04, 5.6867e+04,
    5.3467e+04, 4.8000e+04, 4.3000e+04, 4.0400e+04, 3.9134e+04, 3.5467e+04,
    3.1000e+04, 2.9334e+04, 2.6000e+04, 2.4867e+04, 1.9734e+04, 1.9600e+04,
    1.7800e+04, 1.3467e+04, 1.4467e+04, 1.0333e+04, 9.6668e+03, 1.1400e+04,
    7.6667e+03, 7.2001e+03, 7.1334e+03, 6.4667e+03, 4.8667e+03, 4.8667e+03,
    4.1334e+03, 3.7334e+03, 2.4667e+03, 2.0000e+03
]

# ── 2. Ion implant parameters ─────────────────────────────────────────────────
Rp         = 714.9          # Average range (Å) — from SRIM header
dose       = 1.9e16           # Implant dose (ions/cm²) — adjust as needed
target_depth = Rp           # Query depth = average range

# ── 3. Linear interpolation at target depth ───────────────────────────────────
function interp1(x, y, xi)
    i = searchsortedlast(x, xi)
    i = clamp(i, 1, length(x) - 1)
    t = (xi - x[i]) / (x[i+1] - x[i])
    return y[i] + t * (y[i+1] - y[i])
end

dist_at_Rp = interp1(depth_A, as_dist, target_depth)   # (atoms/cm³)/(atoms/cm²)

# ── 4. Concentration = distribution × dose ───────────────────────────────────
concentration = dist_at_Rp * dose   # atoms/cm³

# ── 5. Results ────────────────────────────────────────────────────────────────
println("=" ^ 55)
println("  As Ion Concentration at Average Range (Rp)")
println("=" ^ 55)
println("  Target depth          : $target_depth Å\n")
println("  Implant dose          : $dose ions/cm²\n")
println("  Distribution value    : $dist_at_Rp (atoms/cm³)/(atoms/cm²)\n")
println("  Concentration         : $concentration atoms/cm³\n")
println("=" ^ 55)

end

function problem7()
    println("Problem 7")
    E = 100u"keV"
    m = 2*75u"u"
    v = upreferred(√(2*E / m))
    println(v)
end

function problem8() 
   println("Problem 8")
   E = 3u"keV"
   N = 0.8*E 
   E_d = 15u"eV"
   println("Damage energy: $N")
   d = upreferred(0.8*N / (2*E_d))
   println("Displacements: $d displacements")
end

function problem9()
   println("Problem 9")
    E = 100u"keV"
    v_E = 0.8 * E
    ρ = 7.87u"g/cm^3"
    N_A = AvogadroConstant
    M = 55.845u"g/mol"
    N = ρ * N_A / M
    E_d = 44u"eV"
    R = 340u"Å"
    println("N = $N")
    dpa = uconvert(u"cm^2", 0.4*v_E / (N*R*E_d))
    println("dpa = $dpa")
end

#  problem1()
#  problem2()
#  problem3and4()
#  problem5()
problem6()
#  problem7()
#  problem8()
#  problem9()
