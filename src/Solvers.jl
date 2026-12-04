function solve_submerged_plate_3d(;
  model = annulus_3d(),         # Mesh
  M::Int = 5,                   # Modes in z to inclulde in integral operator bc
  N::Int = 5,                   # Modes in y to inclulde in integral operator bc
  p::Int = 0,                   # Incoming wave mode in y direction (p=0 → plane wave)
  bc_case = :free,              # Boundary condition at end of plate, currently only :free is supported
  E = 3e+12,                     # Plate Young's modulus
  nu = 0.392,                   # Plate Poisson's ratio
  d = 0.01,                     # Plate thickness
  ρ = 1780,                     # Plate density
  ρw = 1025,                    # Fluid density
  g = 9.81,                     # Gravity
  A = 1.0,                      # Wave amplitude
  T = 4.0,                      # Wave period
  order = 2,                    # Order of FE basis functions
  degree = 2*order,             # Degree of quadrature rule
  degree_rad = 10*order,        # Degree of quadrature rule on radiation boundaries
  μ₁ = order*(order+1),        # Penalty parameter for jump(φ)
  μ₂ = order*(order+1),        # Penalty parameter for jump(∇(w)⋅n_Λ) and clamped BCs
  τ = 0.0001,                   # Drop tolerance for iLU(τ)
  write_triangulations = false, # Write triangulations for debug
  output_dir = "./results/3d_$(string(bc_case))/",
  output_suffix = ""
)
  @assert M>0 && N>0 "Number of modes M and N must be greater than 0"
  @assert bc_case ∈ (:free,) "Currently only support bc_case = :free"
  mkpath(output_dir)

  # Plate properties
  D = Wegert_et_al_2026_SubFEM.build_kl_tensor(3,2,E,nu,d)
  Ib = ρ*d;

  # Fluid properties
  ω = 2π/T
  α = ω^2/g

  # Background model
  write_triangulations && writevtk(model,"$output_dir/model")
  coords = get_node_coordinates(model)
  Lf = abs(maximum(getindex.(coords,1)) - minimum(getindex.(coords,1)))/2
  Bf = abs(maximum(getindex.(coords,2)) - minimum(getindex.(coords,2)))/2
  H = abs(maximum(getindex.(coords,3)) - minimum(getindex.(coords,3)))

  # Incident wave
  km = conj(dispersion_free_surface(α, M, H)/im);
  @assert all(km.*tanh.(km.*H).≈α)
  kmn = stack(map(m->@.(sqrt(km^2 - (m*π/(2*Bf))^2)),0:N))
  k0 = first(km);
  k0p = sqrt(k0^2-(p*π/(2*Bf))^2)
  @assert isreal(k0p) "k₀ₚ must be real, you should decrease p"
  @assert !isreal(kmn[1,:]) "k₀ᵢ is real for all i∈{0,...,N}. You should increase N
  so that at least k_0N is imaginary, otherwise some of the propagating modes will
  be missed in the computation."
  β = -im*g*A/ω
  φ_in((x,y,z),) = β*exp(im*k0p*x)*cosh(k0*(z+H))/cosh(k0*H)*cos(p*π*(y-Bf)/(2*Bf))

  # Triangulations
  Ω = Triangulation(model)
  hmin = mean(CellField(lazy_map(vol->(vol)^(1/3),get_cell_measure(Ω)),Ω))
  Ω_Λ = Skeleton(model,tags=["interior_OUT","interior_T","interior_B"])
  Γ = BoundaryTriangulation(model,tags=["Γ","Γ_end"])
  Ω_T = Triangulation(model,tags=["interior_T"])
  Ω_B = Triangulation(model,tags=["interior_B"])
  Γ_i = InterfaceTriangulation(Ω_B,Ω_T) # Note: plus -> below Γ & minus -> above Γ
  Γ_fs = BoundaryTriangulation(model,tags=["Γ_fs"])
  Γ_in = BoundaryTriangulation(model,tags=["Γ_in"])
  Γ_out = BoundaryTriangulation(model,tags=["Γ_out"])
  Λ = Skeleton(Γ)
  dΩ = Measure(Ω,degree)
  dΩ_Λ = Measure(Ω_Λ,degree)
  dΓ = Measure(Γ,degree)
  dΓ⁺ = Measure(Γ_i.plus,degree)
  dΓ⁻ = Measure(Γ_i.minus,degree)
  dΓ_fs = Measure(Γ_fs,degree)
  dΓ_in = Measure(Γ_in,degree_rad)
  dΓ_out = Measure(Γ_out,degree_rad)
  dΛ = Measure(Λ,degree)
  n_Ω_Λ = get_normal_vector(Ω_Λ)
  n_Λ = get_normal_vector(Λ)

  if write_triangulations
    writevtk(Ω_Λ,"$output_dir/Ω_Λ")
    writevtk(Γ,"$output_dir/Γ")
    writevtk(Γ_i,"$output_dir/Γ_i")
    writevtk(Λ,"$output_dir/Λ")
  end

  # FE spaces
  V = TestFESpace(model,ReferenceFE(lagrangian,Float64,order),vector_type=Vector{ComplexF64},conformity=:L2)
  R = TestFESpace(Γ ,ReferenceFE(lagrangian,Float64,order),vector_type=Vector{ComplexF64})

  VR = MultiFieldFESpace([V,R])

  ## Weak form
  μₚ = 1/ρw; # Result of coercivity

  a((φ,w),(v,r)) = ∫(∇(φ)⋅∇(v))dΩ -
      ∫(ω^2/g*φ*v)dΓ_fs -
      ∫(mean(∇(φ))⋅jump(v*n_Ω_Λ))dΩ_Λ -
      ∫(mean(∇(v))⋅jump(φ*n_Ω_Λ))dΩ_Λ +
      ∫(μ₁/hmin*jump(φ)*jump(v))dΩ_Λ +
      ∫(im*ω*w*v.plus)dΓ⁺ - ∫(im*ω*w*v.minus)dΓ⁻ +
      ∫(-μₚ*im*ω*ρw*φ.plus*r)dΓ⁺ + ∫(μₚ*im*ω*ρw*φ.minus*r)dΓ⁻ -
      ∫(μₚ*Ib*ω^2*w*r + 0im*(w*r))dΓ +
      ∫(μₚ*((D ⊙ ∇∇(w)) ⊙ ∇∇(r)) + 0im*(w*r))dΓ -
      ∫(μₚ*mean(D ⊙ ∇∇(w)) ⊙ jump(∇(r) ⊗ n_Λ) + 0im*mean(w*r))dΛ -
      ∫(μₚ*mean(D ⊙ ∇∇(r)) ⊙ jump(∇(w) ⊗ n_Λ) + 0im*mean(w*r))dΛ +
      ∫(μₚ*maximum(D)*μ₂/hmin*jump(∇(w) ⊗ n_Λ) ⊙ jump(∇(r) ⊗ n_Λ) + 0im*mean(w*r))dΛ
  l((v,r)) = ∫(- 2im*k0p*(φ_in*v))dΓ_in

  op = AffineFEOperator(a,l,VR,VR)

  # Add integral operator -K(φ,v) to op
  Wegert_et_al_2026_SubFEM.enforce_integral_op_3d!(model,op,dΓ_in,dΓ_out,km,kmn,H,Bf)

  # Solve
  K = get_matrix(op); l = get_vector(op)
  Pl = ilu(K, τ = τ)
  x = IterativeSolvers.idrs(K,l;Pl,verbose=true,reltol=1e-13)
  φh, wh = FEFunction(VR,x)

  # Write results
  η = im*ω/g*φh
  η_in = im*ω/g*CellField(φ_in,Γ_fs)

  _output_suffix = isempty(output_suffix) ? output_suffix : "_"*output_suffix;
  writevtk(Ω,"$output_dir/phi$_output_suffix",cellfields=["re(φ)"=>real(φh),"im(φ)"=>imag(φh)])
  writevtk(Γ_fs,"$output_dir/fs$_output_suffix",cellfields=["re(η)"=>real(η),"im(η)"=>imag(η),"re(η_in)"=>real(η_in),"im(η_in)"=>imag(η_in)])
  writevtk(Γ,"$output_dir/w$_output_suffix",cellfields=["re(w)"=>real(wh),"im(w)"=>imag(wh)])

  # Reflection and transmission
  Rj, Tj, q = Wegert_et_al_2026_SubFEM.compute_R0j_and_T0j_3d(p,φh,km,kmn,H,Lf,Bf,β,dΓ_in,dΓ_out)

  if p == 0
    E = abs(Rj[1])^2+abs(Tj[1])^2 +
      1/2*sum((kmn[1,j]/kmn[1,1])*(abs(Rj[j])^2+abs(Tj[j])^2) for j ∈ 2:q)
  else
    E = (2kmn[1,1]/kmn[1,p+1])*(abs(Rj[1])^2+abs(Tj[1])^2) +
      sum((kmn[1,j]/kmn[1,p+1])*(abs(Rj[j])^2+abs(Tj[j])^2) for j ∈ 2:q)
  end

  open("$output_dir/energy_bal$(_output_suffix).txt","w") do io
    println(io,"k0j = $(kmn[1,:])")
    println(io,"Rj = $(Rj)")
    println(io,"Tj = $(Tj)")
    println(io,"1 - E = $(abs(1 - E))")
  end

  return φh, wh, η, Rj, Tj
end

function solve_submerged_plate_2d(;
  model = mesh_2d(),            # Mesh
  M::Int = 5,                   # Modes in z to inclulde in integral operator bc
  bc_case = :free,              # Boundary condition at end of plate, :free, :simply_supported, or :clamped
  E = 3e+12,                     # Plate Young's modulus
  nu = 0.392,                   # Plate Poisson's ratio
  d = 0.01,                     # Plate thickness
  ρ = 1780,                     # Plate density
  ρw = 1025,                    # Fluid density
  g = 9.81,                     # Gravity
  A = 1.0,                      # Wave amplitude
  T = 3.0,                      # Wave period
  order = 2,                    # Order of FE basis functions
  degree = 2*order,             # Degree of quadrature rule
  degree_rad = 10*order,        # Degree of quadrature rule on radiation boundaries
  μ₁ = order*(order+1),        # Penalty parameter for jump(φ)
  μ₂ = order*(order+1),        # Penalty parameter for jump(∇(w)⋅n_Λ) and clamped BCs
  semi_analytic = false,        # Run semi-analytic approach for comparison, only works for horizontal case
  semi_analytic_nx = 1000,      # Number of x points in discretisation for semi-analytic method
  write_triangulations = false, # Write triangulations for debug
  write_output = true,          # Whether or not to write results to disk
  output_dir = "./results/2d_$(string(bc_case))/",
  output_suffix = ""
)
  @assert M>0 "Number of modes must be greater than 0"
  @assert bc_case ∈ (:free,:simply_supported,:clamped) "Currently only support bc_case = :free, :simply_supported, or :clamped"
  write_output && mkpath(output_dir)

  # Plate properties
  D = d^3/12*E/(1-nu^2);
  Ib = ρ*d;

  # Fluid properties
  ω = 2π/T
  α = ω^2/g

  # Background model
  write_output && write_triangulations && writevtk(model,"$output_dir/model")
  coords = get_node_coordinates(model)
  Lf = abs(maximum(getindex.(coords,1)) - minimum(getindex.(coords,1)))/2
  H = abs(maximum(getindex.(coords,2)) - minimum(getindex.(coords,2)))

  # Incident wave
  km = conj(dispersion_free_surface(α, M, H)/im);
  @assert all(km.*tanh.(km.*H).≈α)
  k = first(km);
  β = -im*g*A/ω
  φ_in((x,z),) = β*exp(im*k*x)*cosh(k*(z+H))/cosh(k*H)

  # Triangulations
  Ω = Triangulation(model)
  hmin = mean(CellField(lazy_map(vol->(vol)^(1/2),get_cell_measure(Ω)),Ω))
  Ω_Λ = Skeleton(model,tags=["interior_OUT","interior_T","interior_B"])
  Γ = BoundaryTriangulation(model,tags=["Γ","Γ_end"])
  Ω_T = Triangulation(model,tags=["interior_T"])
  Ω_B = Triangulation(model,tags=["interior_B"])
  Γ_i = InterfaceTriangulation(Ω_B,Ω_T) # Note: plus -> below Γ & minus -> above Γ
  Γ_fs = BoundaryTriangulation(model,tags=["Γ_fs"])
  Γ_in = BoundaryTriangulation(model,tags=["Γ_in"])
  Γ_out = BoundaryTriangulation(model,tags=["Γ_out"])
  Λ = Skeleton(Γ)
  dΩ = Measure(Ω,degree)
  dΩ_Λ = Measure(Ω_Λ,degree)
  dΓ = Measure(Γ,degree)
  dΓ⁺ = Measure(Γ_i.plus,degree)
  dΓ⁻ = Measure(Γ_i.minus,degree)
  dΓ_fs = Measure(Γ_fs,degree)
  dΓ_in = Measure(Γ_in,degree_rad)
  dΓ_out = Measure(Γ_out,degree_rad)
  dΛ = Measure(Λ,degree)
  n_Ω_Λ = get_normal_vector(Ω_Λ)
  n_Λ = get_normal_vector(Λ)

  ∂Γ = BoundaryTriangulation(Γ,tags=["Γ_end"])
  d∂Γ = Measure(∂Γ,degree)
  n_∂Γ = get_normal_vector(∂Γ)

  if write_output && write_triangulations
    writevtk(Ω_Λ,"$output_dir/Ω_Λ")
    writevtk(Γ,"$output_dir/Γ")
    writevtk(Γ_i,"$output_dir/Γ_i")
    writevtk(Λ,"$output_dir/Λ")
    writevtk(∂Γ,"$output_dir/∂Γ",cellfields=["n_∂Γ"=>n_∂Γ])
  end

  # FE spaces
  reffe = ReferenceFE(lagrangian,Float64,order)
  V = TestFESpace(model,reffe,vector_type=Vector{ComplexF64},conformity=:L2)
  if bc_case == :simply_supported || bc_case == :clamped
    R_sp = TestFESpace(Γ ,reffe,vector_type=Vector{ComplexF64},dirichlet_tags=["Γ_end"])
  elseif bc_case == :free
    R_sp = TestFESpace(Γ ,reffe,vector_type=Vector{ComplexF64})
  end

  VR = MultiFieldFESpace([V,R_sp])

  # Weak form
  μₚ = 1/ρw;
  c = bc_case == :clamped ? 1 : 0;

  a((φ,w),(v,r)) = ∫(∇(φ)⋅∇(v))dΩ -
      ∫(ω^2/g*φ*v)dΓ_fs -
      ∫(mean(∇(φ))⋅jump(v*n_Ω_Λ))dΩ_Λ -
      ∫(mean(∇(v))⋅jump(φ*n_Ω_Λ))dΩ_Λ +
      ∫(μ₁/hmin*jump(φ)*jump(v))dΩ_Λ +
      ∫(im*ω*w*v.plus)dΓ⁺ - ∫(im*ω*w*v.minus)dΓ⁻ +
      ∫(-μₚ*im*ω*ρw*φ.plus*r)dΓ⁺ + ∫(μₚ*im*ω*ρw*φ.minus*r)dΓ⁻ -
      ∫(μₚ*Ib*ω^2*w*r + 0im*(w*r))dΓ +
      ∫(μₚ*D*Δ(w)*Δ(r) + 0im*(w*r))dΓ -
      c*∫(μₚ*(D*Δ(w))*(∇(r) ⋅ n_∂Γ) + 0im*(w*r))d∂Γ - # clamped
      c*∫(μₚ*(D*Δ(r))*(∇(w) ⋅ n_∂Γ) + 0im*(w*r))d∂Γ + # clamped
      c*∫(μₚ*D*μ₂/hmin*(∇(w) ⋅ n_∂Γ)*(∇(r) ⋅ n_∂Γ) + 0im*(w*r))d∂Γ - # clamped
      ∫(μₚ*mean(D*Δ(w))*jump(∇(r) ⋅ n_Λ) + 0im*mean(w*r))dΛ -
      ∫(μₚ*mean(D*Δ(r))*jump(∇(w) ⋅ n_Λ) + 0im*mean(w*r))dΛ +
      ∫(μₚ*D*μ₂/hmin*jump(∇(w) ⋅ n_Λ)*jump(∇(r) ⋅ n_Λ) + 0im*mean(w*r))dΛ
  l((v,r)) = ∫(- 2im*k*(φ_in*v))dΓ_in

  op = AffineFEOperator(a,l,VR,VR)

  # Add integral operator -K(φ,v) to op
  Wegert_et_al_2026_SubFEM.enforce_integral_op_2d!(model,op,dΓ_in,dΓ_out,km,H)

  # Solve
  φh, wh = solve(op)

  # Write results
  η = im*ω/g*φh
  η_in = im*ω/g*CellField(φ_in,Γ_fs)

  _output_suffix = isempty(output_suffix) ? output_suffix : "_"*output_suffix;
  if write_output
    writevtk(Ω,"$output_dir/phi$_output_suffix",cellfields=["re(φ)"=>real(φh),"im(φ)"=>imag(φh)])
    writevtk(Γ_fs,"$output_dir/fs$_output_suffix",cellfields=["re(η)"=>real(η),"im(η)"=>imag(η),"re(η_in)"=>real(η_in),"im(η_in)"=>imag(η_in)])
    writevtk(Γ,"$output_dir/w$_output_suffix",cellfields=["re(w)"=>real(wh),"im(w)"=>imag(wh)])
  end

  # Reflection and transmission
  R,T = Wegert_et_al_2026_SubFEM.compute_R0_and_T0_2d(φh,k,H,Lf,β,dΓ_in,dΓ_out)

  if write_output
    open("$output_dir/energy_bal$(_output_suffix).txt","w") do io
      println(io,"km = $km")
      println(io,"abs(R) = $(abs(R))")
      println(io,"abs(T) = $(abs(T))")
      println(io,"1-abs(R)^2-abs(T)^2 = $(1-abs(R)^2-abs(T)^2)")
    end
  end

  cell_h = collect(lazy_map(vol->(vol)^(1/2),get_cell_measure(Ω)))
  Γ_meas = collect(get_cell_measure(Γ))
  info = (;
    V, R_sp, Γ, dΩ, dΓ, dΓ_in, dΓ_out, km,
    h_mean = sum(cell_h)/length(cell_h),
    h_plate = sum(Γ_meas)/length(Γ_meas),
    ncells = num_cells(model),
    ndofs = num_free_dofs(VR)
  )

  # Approach from Wegert et al. 2026 (DOI: 10.1016/j.oceaneng.2026.124792)
  # This only works for a horizontal plate
  if semi_analytic
    p0 = first(first(get_cell_coordinates(Γ)))
    h = abs(p0[2])
    _X = getindex.(unique(reduce(vcat,stack(get_cell_coordinates(Γ)))),1)
    get_cell_coordinates(Γ)
    L = (maximum(_X) - minimum(_X))/2
    R_semi,T_semi = Wegert_et_al_2026_SubFEM.solve_semi_analytic(
      output_dir,write_output;ω,D,Ib,H,h,L,bc_case,g,nx=semi_analytic_nx)
    return φh, wh, η, R, T, R_semi, T_semi, info
  end

  return φh, wh, η, R, T, info
end