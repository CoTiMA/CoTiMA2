using LinearAlgebra, ForwardDiff, Test, Random
include(joinpath(@__DIR__, "../../inst/julia/CtsemJulia.jl"))
using .CtsemJulia
# Independent spectral covariance reference, not the engine's Pade routine.
function oracle(m)
    n=size(m,1)
    A=zeros(n,n)
    for j=1:n, i=j+1:n
        A[i,j]=A[j,i]=m[i,j]
    end
    e=eigen(Symmetric(A))
    Y=e.vectors*Diagonal(exp.(e.values .- maximum(e.values)))*e.vectors'
    C=Y ./ sqrt.(diag(Y)*diag(Y)')
    Diagonal(diag(m))*C*Diagonal(diag(m))
end
function unpack(x,n)
    m=zeros(eltype(x),n,n); k=0
    for j=1:n, i=j:n
        k+=1;m[i,j]=x[k]
    end
    m
end
rng=MersenneTwister(42)
@testset "ctsem4 z covariance and AD" begin
 for n in (1,2,3,4,6), repetition in 1:4
    x=randn(rng,n*(n+1)÷2)
    # Keep diagonals positive with realistic marginal standard deviations.
    m=unpack(x,n);m[diagind(m)].=exp.(m[diagind(m)])
    x=[m[i,j] for j=1:n for i=j:n]
    f=v->vec(CtsemJulia.sdcovsqrt2cov(unpack(v,n),2))
    ref=v->vec(oracle(unpack(v,n)))
    value=reshape(f(x),n,n)
    @test value ≈ oracle(m) rtol=1e-10 atol=1e-10
    @test diag(value) == diag(m).^2
    @test isposdef(Symmetric(value))
    @test CtsemJulia.sdcovsqrt2cov(m,1) ≈ m*m'
    J=ForwardDiff.jacobian(f,x)
    h=1e-5
    central=hcat([(ref(x+h*I(length(x))[:,j])-ref(x-h*I(length(x))[:,j]))/(2h) for j=eachindex(x)]...)
    @test maximum(abs.(J-central)./(1 .+ abs.(central))) < 3e-7
    weights=randn(rng,n*n)
    g=v->dot(weights,f(v))
    H=ForwardDiff.hessian(g,x)
    finiteH=hcat([(ForwardDiff.gradient(g,x+h*I(length(x))[:,j])-ForwardDiff.gradient(g,x-h*I(length(x))[:,j]))/(2h) for j=eachindex(x)]...)
    @test maximum(abs.(H-finiteH)./(1 .+ abs.(finiteH))) < 3e-7
 end
 m=[2.0 0; .5 3.0]
 @test CtsemJulia.sdcovsqrt2cov(m,2)[1,2] ≈ 6*tanh(.5)
 @test CtsemJulia.sdcovsqrt2cov(m,2)[2,2] == 9
 @test_throws ErrorException CtsemJulia.sdcovsqrt2cov(m,3)
 @test isempty(CtsemJulia.sdcovsqrt2cov(zeros(0,0),2))
 for rho in (-800.0,0.0,800.0)
    x=[2.,rho,3.]
    f=v->vec(CtsemJulia.sdcovsqrt2cov(unpack(v,2),2))
    @test all(isfinite,f(x))
    @test all(isfinite,ForwardDiff.jacobian(f,x))
    @test all(isfinite,ForwardDiff.hessian(v->sum(f(v)),x))
    @test f(x)[2] ≈ 6*tanh(rho) atol=1e-9
 end
end
