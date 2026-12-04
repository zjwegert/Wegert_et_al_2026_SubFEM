using CairoMakie, DelimitedFiles
using Wegert_et_al_2026_SubFEM
import Wegert_et_al_2026_SubFEM: mesh_2d
import Wegert_et_al_2026_SubFEM: solve_submerged_plate_2d

# Generate results for different mesh sizes and compare to semi-analytic code
solve_submerged_plate_2d(;model=mesh_2d(;msh_bottom=1.5,h=2.0),
  output_dir="results/2d_mesh_compare",output_suffix="msh=1.5",semi_analytic=true)
solve_submerged_plate_2d(;model=mesh_2d(;msh_bottom=1.0,h=2.0),
  output_dir="results/2d_mesh_compare",output_suffix="msh=1.0")
solve_submerged_plate_2d(;model=mesh_2d(;msh_bottom=0.5,h=2.0),
  output_dir="results/2d_mesh_compare",output_suffix="msh=0.5")
solve_submerged_plate_2d(;model=mesh_2d(;msh_bottom=0.25,h=2.0),
  output_dir="results/2d_mesh_compare",output_suffix="msh=0.25")
solve_submerged_plate_2d(;model=mesh_2d(;msh_bottom=0.1,h=2.0),
  output_dir="results/2d_mesh_compare",output_suffix="msh=0.1")

# Generate plots of |R| and |T| as a function of the period
#  Note that this takes awhile because the semi-analytic method is run
#  at high resolution
# Ts = collect(1:0.01:5)
# model = mesh_2d(;msh_bottom=0.1,h=2.0)
# R = zeros(ComplexF64,length(Ts))
# T = zeros(ComplexF64,length(Ts))
# R_semi = zeros(ComplexF64,length(Ts))
# T_semi = zeros(ComplexF64,length(Ts))
# mkpath("./results/R_and_T_data")
# for i ∈ eachindex(Ts)
#   println("Running case $(i)/$(length(Ts))")
#   _, _, _, Ri, Ti, Ri_semi, Ti_semi = solve_submerged_plate_2d(;
#     model,T=Ts[i],write_output=false,semi_analytic=true,semi_analytic_nx=1000)
#   R[i] = Ri; T[i] = Ti
#   R_semi[i] = Ri_semi; T_semi[i] = Ti_semi
# end
# writedlm("./results/R_and_T_data/R_and_T.txt",hcat(Ts,R,T,R_semi,T_semi),',')
# Outputs
if isfile("./results/R_and_T_data/R_and_T.txt")
  data = readdlm("./results/R_and_T_data/R_and_T.txt",',',ComplexF64)
  Ts = data[:,1]; R = data[:,2]; T = data[:,3]; R_semi = data[:,4]; T_semi = data[:,5];
  fig = with_theme(theme_latexfonts()) do
      fig = Figure(fontsize = 24,size=(900,500))
      ax = Axis(fig[1, 1], xlabel = L"T_s", ylabel=L"|R|,~|T|",
          yminorticksvisible = true,yminorgridvisible = true,
          xminorticksvisible = true,xminorgridvisible = true)
      lines!(ax,abs.(Ts),abs.(R),label=L"|R_{\mathrm{FEM}}|",linestyle=:solid, linewidth = 4)
      lines!(ax,abs.(Ts),abs.(R_semi),label=L"|R|",linestyle=:dash, linewidth = 4)
      lines!(ax,abs.(Ts),abs.(T),label=L"|T_{\mathrm{FEM}}|",linestyle=:solid, linewidth = 4)
      lines!(ax,abs.(Ts),abs.(T_semi),label=L"|T|",linestyle=:dash, linewidth = 4)
      Legend(fig[1,2],ax,orientation=:vertical, )
      ax2 = Axis(fig[2, 1], yscale=log10, xlabel = L"T_s", ylabel=L"|\xi|",
          )
      lines!(ax2,abs.(Ts),abs.(1 .-abs2.(R)-abs2.(T)),label=L"\xi_{\mathrm{FEM}}",linestyle=:solid, linewidth = 4)
      lines!(ax2,abs.(Ts),abs.(1 .-abs2.(R_semi)-abs2.(T_semi)),label=L"\xi",linestyle=:solid, linewidth = 4)
      ylims!(ax2,5e-17,5e-8)
      Legend(fig[2,2],ax2,orientation=:vertical, )
      fig
  end;
  save("results/R_and_T_data/R_and_T.png",fig, px_per_unit = 4)
else
  @warn "R_and_T.txt not found. Please rerun data generation"
end

# Slanted plate
model = mesh_2d(;p1=(-10,-0.5),p2=(10,-7),msh_bottom=0.25)
solve_submerged_plate_2d(;model,output_dir="results/slanted_simply_supp",bc_case=:simply_supported)
solve_submerged_plate_2d(;model,output_dir="results/slanted_free",bc_case=:free)