using LinearAlgebra, ForwardDiff, DelimitedFiles
include(joinpath(@__DIR__, "../../inst/julia/CtsemJulia.jl"))
include(joinpath(@__DIR__, "fixtures/ctsem4-standata.jl"))
reference=readdlm(joinpath(@__DIR__, "fixtures/ctsem4-reference-points.csv"),',',Float64)
for row in eachrow(reference)
 x=collect(row[1:9]);value=CtsemJulia.ctsem_loglik(x,sd).loglik
 gradient=ForwardDiff.gradient(v->CtsemJulia.ctsem_loglik(v,sd).loglik,x)
 bysubject=sum(CtsemJulia.ctsem_loglik_by_subject(x,sd;threaded=false))
 @assert abs(bysubject-value)<1e-7
 gradient_by_subject=ForwardDiff.gradient(v->sum(CtsemJulia.ctsem_loglik_by_subject(v,sd;threaded=false)),x)
 @assert maximum(abs.(gradient_by_subject-gradient))<1e-6
 le=abs(value-row[10]);ge=maximum(abs.(gradient-row[11:19]))
 println("q21=",x[6]," likelihood error=",le," gradient error=",ge);flush(stdout)
 @assert le < 1e-7
 @assert ge < 1e-6
end
println("PASS: four likelihoods and 36 gradient components agree with independent R Gaussian reference.")
