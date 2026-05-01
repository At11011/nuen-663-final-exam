### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ 19b9fdde-2c90-11f1-8c1e-9d3e82b3d76e
using Handcalcs, PhysicalConstants.CODATA2018, Unitful

# ╔═╡ e4d9e059-4622-4c27-afd5-0bb5095159e9
md"""
# NUEN Homework 2

## Problem 1

For the nuclear stopping cross-section:

$$S_n(E) = \frac{C_mE^{l-2m}}{1-m}\left[\frac{4 M_1 M_2}{(M_1 + M_2)^2}\right]^{1 - m}$$

Calculate the nuclear stopping cross-sections and $dE/dx|_n$ for energies 0.1 and 1.0.
"""

# ╔═╡ 95e446f3-4633-44bb-91a9-f0335c1fa093
md"""
For ε = 0.1:
"""

# ╔═╡ c8d0e0f0-f9d8-454a-b847-0c041b4eae0e
begin
	Z_1 = 29; # Copper
	M_1 = 63.546u"u"; # Copper
	Z_2 = 28; # Nickel
	M_2 = 58.693u"u"; # Nickel
	a_0 = 5.2918e-11u"m"; # Bohr radius
	e = 14.4u"eV^(1/2)*Å^(1/2)" # Elementary charge
	ε_1 = 0.1
	ε_2 = 1.0
end;

# ╔═╡ 176d6c66-5387-437e-9284-bffb3b4df35a
function S_n_1(ε)
	if ε < 0.2
		m = 1/3
		λ_m = 1.309
	elseif ε < 2
		m = 1/2
		λ_m = 0.327
	else
		m = 1
		λ_m = 0.5
	end
	
	output = @handcalcs begin
		a_TF = 0.8853 * a_0 / (Z_1^0.23 + Z_2^0.23)
		E = ε*Z_1*Z_2*e^2*(M_1+M_2)/(M_2 * a_TF) |> u"eV"
		C_m = π / 2 * λ_m * a_TF^2 * (2 * Z_1 * Z_2 * e^2 / a_TF)^(2m) * (M_1 / M_2)^m
		S_n = C_m * E^(1 - 2m) / (1-m) * (4M_1 * M_2 / (M_1 + M_2)^2)^(1-m) |> u"eV*cm^2"
	end len = :long
	println("Lab energy at ε = $ε: $E")
	println("Nuclear stopping cross-section at ε = $ε: $S_n")
	output
end

# ╔═╡ 9a49a7a5-4bc6-4b60-8a97-6dd694abecf8
md"""
For ε = $ε_1:
"""

# ╔═╡ 3295fb6f-d05a-4c1a-87df-00bb205bba06
S_n_1(ε_1)

# ╔═╡ 1487ef0e-8ce3-4a69-a567-e108d0a58af9
md"""
For ε = $ε_2:
"""

# ╔═╡ 6af7d9a9-26db-4a47-80a8-2342d82a2838
S_n_1(ε_2)

# ╔═╡ 3163f974-928c-42d8-a622-c1c882c810cc
md"""
## Problem 2
"""

# ╔═╡ 802b0226-ac26-48bc-8949-2d5cf7d5b320
ε_calc(E) = 32.53 * M_2 * E / (Z_1 * Z_2 * (M_1 + M_2)*(Z_1^0.23 + Z_2^0.23))

# ╔═╡ 8862b279-de05-4cbe-ab99-35515cbb370b
S_n_ε(ε) = 0.5log(1 + 1.1383ε) / (ε + 0.01321*ε^0.21226 + 0.19593*ε^0.5) * 1u"eV * cm^2"

# ╔═╡ 0f0d83fc-4ea3-43bf-8d7c-942b8e9ccfc4
function S_n_E(ε)
	@handcalcs begin
		a_TF = 0.8853 * a_0 / (Z_1^0.23 + Z_2^0.23)
		E = ε*Z_1*Z_2*e^2*(M_1+M_2)/(M_2 * a_TF) |> u"eV"
		S_n = 8.462e-15 * Z_1 * Z_2 * M_1 * S_n_ε(ε) / ((M_1 + M_2) * (Z_1^0.23 + Z_2^0.23))
	end len = :long
end

# ╔═╡ dfc645b3-cfe0-4176-8fde-702deef3defe
begin
	@handcalcs begin
		a_TF = 0.8853 * a_0 / (Z_1^0.23 + Z_2^0.23)
		E_0_1 = ε_1*Z_1*Z_2*e^2*(M_1+M_2)/(M_2 * a_TF) |> u"keV" 
		ε_a = 32.53 * M_2 * E_0_1 / (Z_1 * Z_2 * (M_1 + M_2)*(Z_1^0.23 + Z_2^0.23))
		E_0_2 = ε_2*Z_1*Z_2*e^2*(M_1+M_2)/(M_2 * a_TF) |> u"keV"
		ε_b = 32.53 * M_2 * E_0_2 / (Z_1 * Z_2 * (M_1 + M_2)*(Z_1^0.23 + Z_2^0.23))
	end len = :long
end

# ╔═╡ d22370a4-a392-4798-acd1-7e7ffd2768a3
S_n_E(ustrip(ε_a))

# ╔═╡ a60b9c67-ffdf-4609-b4dd-c60147aadaed
S_n_E(ustrip(ε_b))

# ╔═╡ e3691899-e1eb-4b8a-a081-7c9085cd5cd6
md"""
## Problem 3

High energy electron stopping:

$$- \frac{dE}{dx} \Biggr|_e \cong \frac{2\pi Z_1^2e^4}{E}NZ_2\left(\frac{M_1}{m_e}\right)\ln\frac{2m_ev^2}{I} I \approx 10Z_2,\  \text{average excitation energy}$$

In the electronic stopping high-velocity regime, what is the
value of $dE/dx|_e$ for 10 MeV Ar in Cu
(use Eq. 5.39)?  Is 10 MeV Ar in the
high-velocity fully-stripped regime?

Low energy electronic stopping:

$$S_e(E) = 3.83\frac{Z_1^{7/6}Z_2}{(Z_1^{2/3} + Z_2^{2/3})^{3/2}} \left( \frac{E}{M_1} \right)^{1/2} = K_LE^{1/2}$$

$$K_L = 3.83\frac{Z_1^{7/6}Z_2}{M_1^{1/2}(Z_1^{2/3} + Z_2^{2/3})^{3/2}}$$

Calculate the $k$-factor in the low energy stopping cross-section
for As ions $Z_1 = 33, M_1 = 75$ incident on Si
$Z_2 = 14, M_2 = 28$ and Cu ions incident on Ni.

What are the values of Se at 10 keV
and 100 keV?
"""

# ╔═╡ 0092c210-fbbb-4684-b36b-d7ca32109730
begin
	Z_1_Ar = 18
	M_1_Ar = 39.948u"u"
	Z_2_Cu = 29
	M_2_Cu = 63.546u"u"
	I = 10u"eV"*Z_2
	αc = 2.19e6u"m/s"
	ρ_Cu = 8.96u"g/cm^3"
	m_e = ElectronMass
end;

# ╔═╡ caa317a4-936a-4d8c-b02e-8ce32a2b6545
function EdX_high(E)
	result = 
	@handcalcs begin
		N = ρ_Cu / M_2_Cu |> u"cm^-3"
		v = √(2E/M_2_Cu) |> u"m/s"
		dEdX = 2\pi*Z_1_Ar^2*e^4 / E * N * Z_2_Cu * (M_1_Ar / m_e) * log(2m_e * v^2/I) |> u"eV/μm"
	end len = :long
	println("Ar speed at $E: $v")
	result
end

# ╔═╡ 2a70bf0f-3f23-429e-99c8-2160eb0285a3
EdX_high(10u"MeV")

# ╔═╡ 26ad9e0e-a19e-4d0d-ba27-3d87cd2b55df
@handcalcs begin
	v_e = Z_1^(2/3)*αc
end

# ╔═╡ 7f151cce-4e48-4201-9af8-84e8ad710853
md"""
Because the speed of Ar at 10 MeV is much lower than the Bohr velocity, the atom is not fully stripped.
"""

# ╔═╡ fa141a78-affd-47f4-a31a-9d71cf5991da
begin
	Z_1_As = 33
	M_1_As = 75
	Z_2_Si = 33
	M_2_Si = 75
	Z_2_Ni = 28
	M_2_Ni = 59
	S_e_low_factor = 1u"keV*cm^2*u^(1/2)*keV^(-1/2)"
end

# ╔═╡ 549daacf-7aff-420b-b8c1-17ff651e6c37
function S_e_low(E)
	@handcalcs begin
		K_L = 3.83 * Z_1^(7/6) * Z_2 / (Z_1^(2/3) + Z_2^(2/3))^(3/2) / M_1^(1/2)
		S_e = K_L*E^(1/2) *S_e_low_factor
	end len = :long
end

# ╔═╡ 34266b75-4843-411c-b608-fe16af7f061b
S_e_low(10u"keV")

# ╔═╡ 43ba6754-8413-4412-b5ab-55fade9d146b
S_e_low(100u"keV")

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
Handcalcs = "e8a07092-c156-4455-ab8e-ed8bc81edefb"
PhysicalConstants = "5ad8b20f-a522-5ce9-bfc9-ddf1d5bda6ab"
Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[compat]
Handcalcs = "~0.5.4"
PhysicalConstants = "~0.2.4"
Unitful = "~1.28.0"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.12.5"
manifest_format = "2.0"
project_hash = "2b0326efecd6e514584ab21b80aca50b0279cd1a"

[[deps.AbstractTrees]]
git-tree-sha1 = "2d9c9a55f9c93e8887ad391fbae72f8ef55e1177"
uuid = "1520ce14-60c1-5f80-bbc7-55ef81b5835c"
version = "0.4.5"

[[deps.Accessors]]
deps = ["CompositionsBase", "ConstructionBase", "Dates", "InverseFunctions", "MacroTools"]
git-tree-sha1 = "856ecd7cebb68e5fc87abecd2326ad59f0f911f3"
uuid = "7d9f7c33-5ae7-4f3b-8dc6-eff91059b697"
version = "0.1.43"

    [deps.Accessors.extensions]
    AxisKeysExt = "AxisKeys"
    IntervalSetsExt = "IntervalSets"
    LinearAlgebraExt = "LinearAlgebra"
    StaticArraysExt = "StaticArrays"
    StructArraysExt = "StructArrays"
    TestExt = "Test"
    UnitfulExt = "Unitful"

    [deps.Accessors.weakdeps]
    AxisKeys = "94b1ba4f-4ee9-5380-92f1-94cde586c3c5"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    StructArrays = "09ab397b-f2b6-538f-b94a-2f83cf4a842a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Calculus]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "9cb23bbb1127eefb022b022481466c0f1127d430"
uuid = "49dc2e85-a5d0-5ad3-a950-438e2897f1b9"
version = "0.5.2"

[[deps.CodeTracking]]
deps = ["InteractiveUtils", "UUIDs"]
git-tree-sha1 = "b7231a755812695b8046e8471ddc34c8268cbad5"
uuid = "da1fd8a2-8d9e-5ec2-8556-3022fb5608a2"
version = "3.0.0"

[[deps.CommonSolve]]
git-tree-sha1 = "78ea4ddbcf9c241827e7035c3a03e2e456711470"
uuid = "38540f10-b2f7-11e9-35d8-d573e4eb0ff2"
version = "0.2.6"

[[deps.Compiler]]
git-tree-sha1 = "382d79bfe72a406294faca39ef0c3cef6e6ce1f1"
uuid = "807dbc54-b67e-4c79-8afb-eafe4df6f2e1"
version = "0.1.1"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.3.0+1"

[[deps.CompositionsBase]]
git-tree-sha1 = "802bb88cd69dfd1509f6670416bd4434015693ad"
uuid = "a33af91c-f02d-484b-be07-31d278c5ca2b"
version = "0.1.2"
weakdeps = ["InverseFunctions"]

    [deps.CompositionsBase.extensions]
    CompositionsBaseInverseFunctionsExt = "InverseFunctions"

[[deps.ConstructionBase]]
git-tree-sha1 = "b4b092499347b18a015186eae3042f72267106cb"
uuid = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
version = "1.6.0"

    [deps.ConstructionBase.extensions]
    ConstructionBaseIntervalSetsExt = "IntervalSets"
    ConstructionBaseLinearAlgebraExt = "LinearAlgebra"
    ConstructionBaseStaticArraysExt = "StaticArrays"

    [deps.ConstructionBase.weakdeps]
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.Ghostscript_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Zlib_jll"]
git-tree-sha1 = "38044a04637976140074d0b0621c1edf0eb531fd"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "9.55.1+0"

[[deps.Handcalcs]]
deps = ["AbstractTrees", "CodeTracking", "InteractiveUtils", "LaTeXStrings", "Latexify", "MacroTools", "PrecompileTools", "Revise", "TestHandcalcFunctions"]
git-tree-sha1 = "6c1d1cc641e110b551ded513dbe3d2249c7ed558"
uuid = "e8a07092-c156-4455-ab8e-ed8bc81edefb"
version = "0.5.4"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.InverseFunctions]]
git-tree-sha1 = "a779299d77cd080bf77b97535acecd73e1c5e5cb"
uuid = "3587e190-3f89-42d0-90ee-14403ec27112"
version = "0.1.17"

    [deps.InverseFunctions.extensions]
    InverseFunctionsDatesExt = "Dates"
    InverseFunctionsTestExt = "Test"

    [deps.InverseFunctions.weakdeps]
    Dates = "ade2ca70-3891-5945-98fb-dc099432e06a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "0533e564aae234aff59ab625543145446d8b6ec2"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.7.1"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6893345fd6658c8e475d40155789f4860ac3b21"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.1.4+0"

[[deps.JuliaInterpreter]]
deps = ["CodeTracking", "InteractiveUtils", "Random", "UUIDs"]
git-tree-sha1 = "3d3b79166e2a0afcf875df20db110af91ad3ab61"
uuid = "aa1ae85d-cabe-5617-a682-6adf51b2e16a"
version = "0.10.11"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "dda21b8cbd6a6c40d9d02a73230f9d70fed6918c"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.0"

[[deps.Latexify]]
deps = ["Format", "Ghostscript_jll", "InteractiveUtils", "LaTeXStrings", "MacroTools", "Markdown", "OrderedCollections", "Requires"]
git-tree-sha1 = "44f93c47f9cd6c7e431f2f2091fcba8f01cd7e8f"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.10"

    [deps.Latexify.extensions]
    DataFramesExt = "DataFrames"
    SparseArraysExt = "SparseArrays"
    SymEngineExt = "SymEngine"
    TectonicExt = "tectonic_jll"

    [deps.Latexify.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SymEngine = "123dc426-2d89-5057-bbad-38513e3affd8"
    tectonic_jll = "d7dd28d6-a5e6-559c-9131-7eb760cdacc5"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "OpenSSL_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.0+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "Libdl", "OpenSSL_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.3+1"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.12.0"

[[deps.LoweredCodeUtils]]
deps = ["CodeTracking", "Compiler", "JuliaInterpreter"]
git-tree-sha1 = "5d4278f755440f70648d80cc6225f51e78e94094"
uuid = "6f1432cf-f94c-5a45-995e-cdbf5db27b0b"
version = "3.5.1"

[[deps.MacroTools]]
git-tree-sha1 = "1e0228a030642014fe5cfe68c2c0a818f9e3f522"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.16"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.Measurements]]
deps = ["Calculus", "LinearAlgebra", "Printf"]
git-tree-sha1 = "cb47f69a1cab9dcec7ff4a5d6e163410d6905866"
uuid = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
version = "2.14.1"

    [deps.Measurements.extensions]
    MeasurementsBaseTypeExt = "BaseType"
    MeasurementsJunoExt = "Juno"
    MeasurementsMakieExt = "Makie"
    MeasurementsRecipesBaseExt = "RecipesBase"
    MeasurementsSpecialFunctionsExt = "SpecialFunctions"
    MeasurementsUnitfulExt = "Unitful"

    [deps.Measurements.weakdeps]
    BaseType = "7fbed51b-1ef5-4d67-9085-a4a9b26f478c"
    Juno = "e5e0dc1b-0480-54bc-9374-aad01c23163d"
    Makie = "ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"
    RecipesBase = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
    SpecialFunctions = "276daf66-3868-5448-9aa4-cd146d93841b"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.29+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.4+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "05868e21324cede2207c6f0f466b4bfef6d5e7ee"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "1.8.1"

[[deps.PhysicalConstants]]
deps = ["Measurements", "Roots", "Unitful"]
git-tree-sha1 = "9be04ab1a9e54508348a2aacb5b5a4f04c85d397"
uuid = "5ad8b20f-a522-5ce9-bfc9-ddf1d5bda6ab"
version = "0.2.4"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "07a921781cab75691315adc645096ed5e370cb77"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.3.3"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "8b770b60760d4451834fe79dd483e318eee709c4"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.5.2"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.REPL]]
deps = ["InteractiveUtils", "JuliaSyntaxHighlighting", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.Revise]]
deps = ["CodeTracking", "FileWatching", "InteractiveUtils", "JuliaInterpreter", "LibGit2", "LoweredCodeUtils", "OrderedCollections", "Preferences", "REPL", "UUIDs"]
git-tree-sha1 = "d97d78d4fc5f858d8ce44f6b88bc972f2023f51d"
uuid = "295af30f-e4ad-537b-8983-00126c2a3abe"
version = "3.14.0"

    [deps.Revise.extensions]
    DistributedExt = "Distributed"

    [deps.Revise.weakdeps]
    Distributed = "8ba89e20-285c-5b6f-9357-94700520ee1b"

[[deps.Roots]]
deps = ["Accessors", "CommonSolve", "Printf"]
git-tree-sha1 = "10a488dbecb88a9679c8f357d383d7d83dcc748d"
uuid = "f2b01f46-fcfa-551c-844a-d8ac1e96c665"
version = "2.2.13"

    [deps.Roots.extensions]
    RootsChainRulesCoreExt = "ChainRulesCore"
    RootsForwardDiffExt = "ForwardDiff"
    RootsIntervalRootFindingExt = "IntervalRootFinding"
    RootsSymPyExt = "SymPy"
    RootsSymPyPythonCallExt = "SymPyPythonCall"
    RootsUnitfulExt = "Unitful"

    [deps.Roots.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    IntervalRootFinding = "d2bf35a9-74e0-55ec-b149-d360ff49b807"
    SymPy = "24249f21-da20-56a4-8eb1-6a02cf4ae2e6"
    SymPyPythonCall = "bc8888f7-b21e-4b7c-a06a-5d9c9496438c"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "0.7.0"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.TestHandcalcFunctions]]
git-tree-sha1 = "54dac4d0a0cd2fc20ceb72e0635ee3c74b24b840"
uuid = "6ba57fb7-81df-4b24-8e8e-a3885b6fcae7"
version = "0.2.4"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.Unitful]]
deps = ["Dates", "LinearAlgebra", "Random"]
git-tree-sha1 = "57e1b2c9de4bd6f40ecb9de4ac1797b81970d008"
uuid = "1986cc42-f94f-5a68-af5c-568840ba703d"
version = "1.28.0"

    [deps.Unitful.extensions]
    ConstructionBaseUnitfulExt = "ConstructionBase"
    ForwardDiffExt = "ForwardDiff"
    InverseFunctionsUnitfulExt = "InverseFunctions"
    LatexifyExt = ["Latexify", "LaTeXStrings"]
    NaNMathExt = "NaNMath"
    PrintfExt = "Printf"

    [deps.Unitful.weakdeps]
    ConstructionBase = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"
    LaTeXStrings = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
    Latexify = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
    NaNMath = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
    Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.1+2"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"
"""

# ╔═╡ Cell order:
# ╠═19b9fdde-2c90-11f1-8c1e-9d3e82b3d76e
# ╟─e4d9e059-4622-4c27-afd5-0bb5095159e9
# ╟─95e446f3-4633-44bb-91a9-f0335c1fa093
# ╠═c8d0e0f0-f9d8-454a-b847-0c041b4eae0e
# ╠═176d6c66-5387-437e-9284-bffb3b4df35a
# ╟─9a49a7a5-4bc6-4b60-8a97-6dd694abecf8
# ╠═3295fb6f-d05a-4c1a-87df-00bb205bba06
# ╠═1487ef0e-8ce3-4a69-a567-e108d0a58af9
# ╠═6af7d9a9-26db-4a47-80a8-2342d82a2838
# ╟─3163f974-928c-42d8-a622-c1c882c810cc
# ╠═802b0226-ac26-48bc-8949-2d5cf7d5b320
# ╠═8862b279-de05-4cbe-ab99-35515cbb370b
# ╠═0f0d83fc-4ea3-43bf-8d7c-942b8e9ccfc4
# ╠═dfc645b3-cfe0-4176-8fde-702deef3defe
# ╟─d22370a4-a392-4798-acd1-7e7ffd2768a3
# ╟─a60b9c67-ffdf-4609-b4dd-c60147aadaed
# ╟─e3691899-e1eb-4b8a-a081-7c9085cd5cd6
# ╠═0092c210-fbbb-4684-b36b-d7ca32109730
# ╠═caa317a4-936a-4d8c-b02e-8ce32a2b6545
# ╠═2a70bf0f-3f23-429e-99c8-2160eb0285a3
# ╠═26ad9e0e-a19e-4d0d-ba27-3d87cd2b55df
# ╟─7f151cce-4e48-4201-9af8-84e8ad710853
# ╠═fa141a78-affd-47f4-a31a-9d71cf5991da
# ╠═549daacf-7aff-420b-b8c1-17ff651e6c37
# ╠═34266b75-4843-411c-b608-fe16af7f061b
# ╠═43ba6754-8413-4412-b5ab-55fade9d146b
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
