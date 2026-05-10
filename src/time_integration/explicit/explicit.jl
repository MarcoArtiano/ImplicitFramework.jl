

struct EXButcher{MatrixType <: AbstractArray, VectorType <: AbstractArray} <: RKTableau
a::MatrixType
b::VectorType
c::VectorType
end

abstract type RKEX{N} end

stages(::RKEX{N}) where {N} = N

struct SSP22 <: RKEX{2} end
function RKTableau(alg::SSP22, RealT)
    nstage = stages(alg) 
    a = zeros(RealT, nstage, nstage)
    a[2, 1] = 1
    b = zeros(RealT, nstage)
    b[1] = 1 // 2
    b[2] = 1 // 2
    c = zeros(RealT, nstage)
    c[2] = 1
    return EXButcher(a, b, c)
end

struct SSP33 <: RKEX{3} end
function RKTableau(alg::SSP33, RealT)

	nstage = 3
    a = zeros(RealT, nstage, nstage)
    a[2, 1] = 1
    a[3, 1] = 1 // 4
    a[3, 2] = 1 // 4

    b = zeros(RealT, nstage)
    b[1] = 1 // 6
    b[2] = 1 // 6
    b[3] = 2 // 3

    c = zeros(RealT, nstage)
    c[2] = 1
    c[3] = 1 // 2
    return EXButcher(a, b, c)
end

struct SSP23 <: RKEX{3} end
function RKTableau(alg::SSP23, RealT)
 nstage = 3
    a = zeros(RealT, nstage, nstage)
    a[3, 2] = 1
    b = zeros(RealT, nstage)
    b[2] = 1 // 2
    b[3] = 1 // 2
    c = zeros(RealT, nstage)
    c[3] = 1
    return EXButcher(a, b, c)
end

struct SSP34 <: RKEX{4} end
function RKTableau(alg::SSP34, RealT)
    nstage = 4
    a = zeros(RealT, nstage, nstage)
    a[3, 2] = 1
    a[4, 2] = 1 // 4
    a[4, 3] = 1 // 4
    b = zeros(RealT, nstage)
    b[2] = 1 // 6
    b[3] = 1 // 6
    b[4] = 2 // 3
    c = zeros(RealT, nstage)
    c[3] = 1
    c[4] = 1 // 2
    return EXButcher(a, b, c)
end

struct KenCarp47 <: RKEX{7} end
function RKTableau(alg::KenCarp47, RealT)
 nstage = 7
    gamma = RealT(1235) / RealT(10_000)

    c_ex = zeros(RealT, nstage)
    c_ex[2] = RealT(247) / RealT(1000)
    c_ex[3] = RealT(4276536705230) / RealT(10142255878289)
    c_ex[4] = RealT(67) / RealT(200)
    c_ex[5] = RealT(3) / RealT(40)
    c_ex[6] = RealT(7) / RealT(10)
    c_ex[7] = RealT(1)

    b_ex = zeros(RealT, nstage)
    b_ex[3] = RealT(9164257142617) / RealT(17756377923965)
    b_ex[4] = RealT(-10812980402763) / RealT(74029279521829)
    b_ex[5] = RealT(1335994250573) / RealT(5691609445217)
    b_ex[6] = RealT(2273837961795) / RealT(8368240463276)
    b_ex[7] = RealT(247) / RealT(2000)

    a_ex = zeros(RealT, nstage, nstage)
    a_ex[2, 1] = c_ex[2]
    a_ex[3, 1] = RealT(247) / RealT(4000)
    a_ex[3, 2] = RealT(2694949928731) / RealT(7487940209513)
    a_ex[4, 1] = RealT(464650059369) / RealT(8764239774964)
    a_ex[4, 2] = RealT(878889893998) / RealT(2444806327765)
    a_ex[4, 3] = RealT(-952945855348) / RealT(12294611323341)
    a_ex[5, 1] = RealT(476636172619) / RealT(8159180917465)
    a_ex[5, 2] = RealT(-1271469283451) / RealT(7793814740893)
    a_ex[5, 3] = RealT(-859560642026) / RealT(4356155882851)
    a_ex[5, 4] = RealT(1723805262919) / RealT(4571918432560)
    a_ex[6, 1] = RealT(6338158500785) / RealT(11769362343261)
    a_ex[6, 2] = RealT(-4970555480458) / RealT(10924838743837)
    a_ex[6, 3] = RealT(3326578051521) / RealT(2647936831840)
    a_ex[6, 4] = RealT(-880713585975) / RealT(1841400956686)
    a_ex[6, 5] = RealT(-1428733748635) / RealT(8843423958496)
    a_ex[7, 1] = RealT(760814592956) / RealT(3276306540349)
    a_ex[7, 2] = a_ex[7, 1]
    a_ex[7, 3] = RealT(-47223648122716) / RealT(6934462133451)
    a_ex[7, 4] = RealT(71187472546993) / RealT(9669769126921)
    a_ex[7, 5] = RealT(-13330509492149) / RealT(9695768672337)
    a_ex[7, 6] = RealT(11565764226357) / RealT(8513123442827)
    @assert c_ex ≈ sum(a_ex, dims = 2)
	return EXButcher(a_ex, b_ex, c_ex)
end
