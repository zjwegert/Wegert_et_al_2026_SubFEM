using CairoMakie, DelimitedFiles, Printf
using Gridap, Gridap.Geometry, Gridap.FESpaces, Gridap.CellData
using Wegert_et_al_2026_SubFEM
import Wegert_et_al_2026_SubFEM: mesh_2d, solve_submerged_plate_2d

function compute_same_mesh_norms(φ, w, info)
  φ_L2 =  sqrt(max(real(sum(∫(abs2(φ))info.dΩ)),0))
  φ_H1_semi = sqrt(max(real(sum(∫(conj(∇(φ)) ⋅ ∇(φ))info.dΩ)),0))
  w_L2 =  sqrt(max(real(sum(∫(abs2(w))info.dΓ)),0))
  w_H1_semi = sqrt(max(real(sum(∫(conj(∇(w)) ⋅ ∇(w))info.dΓ)),0))
  w_H2_semi = sqrt(max(real(sum(∫(abs2(Δ(w)))info.dΓ)),0))
  return (;
    φ_L2, φ_H1_semi, w_L2, w_H1_semi, w_H2_semi
  )
end

function evaluate_fixed_Lf(
  Lf::Float64,
  M_sweep::AbstractVector{Int};
  msh = 0.1,
  h_sub = 2.0,
  H = 10.0,
  L = 10.0,
  bc_case = :free,
  order::Int = 2,
  degree::Int = 2 * order,
  degree_rad::Int = 10 * order,
  μ₁ = 4 * order * (order + 1),
  μ₂ = 4 * order * (order + 1),
  M_ref::Int = 25,
  model = mesh_2d(; Lf=Lf, H=H, h=h_sub, msh_bottom=msh)
)
  ΔL = Lf - L
  Ms = sort(unique(vcat(M_sweep, [M_ref])))

  sols = Dict{Int, Any}()
  info_ref = nothing
  for M in Ms
    t_solve = @elapsed begin
      φh, wh, _, Rc, Tc, info = solve_submerged_plate_2d(;
        model, M, bc_case, order, degree, degree_rad, μ₁, μ₂, write_output=false
      )
    end
    eb = abs(1 - abs2(Rc) - abs2(Tc))
    sols[M] = (; φh, wh, R_coeff=Rc, T_coeff=Tc, eb, t_solve)
    if M == M_ref
      info_ref = info
    end
  end

  s_ref = sols[M_ref]
  errs = Dict{Tuple{Float64, Int}, Any}()

  for M in M_sweep
    s = sols[M]
    dφ = FEFunction(info_ref.V, get_free_dof_values(s.φh) - get_free_dof_values(s_ref.φh))
    dw = FEFunction(info_ref.R_sp, get_free_dof_values(s.wh) - get_free_dof_values(s_ref.wh))
    en = compute_same_mesh_norms(dφ, dw, info_ref)

    dR_loc = abs(s.R_coeff - s_ref.R_coeff)
    dT_loc = abs(s.T_coeff - s_ref.T_coeff)

    # dispersion_free_surface(α, M, H) returns M+1 roots (k_0 + M evanescent modes), so first omitted mode is index M+2
    κ_next = (M + 2 <= length(info_ref.km)) ? imag(info_ref.km[M + 2]) : NaN
    decay_1way = isnan(κ_next) ? NaN : exp(-κ_next * ΔL)
    decay_2way = isnan(κ_next) ? NaN : exp(-2 * κ_next * ΔL)

    errs[(Lf, M)] = (;
      Lf, ΔL, M, M_ref, msh, μ₁, μ₂,
      φ_L2_abs = en.φ_L2,
      φ_H1_abs = en.φ_H1_semi,
      w_L2_abs = en.w_L2,
      w_H1_abs = en.w_H1_semi,
      w_H2_abs = en.w_H2_semi,
      dR_abs = dR_loc,
      dT_abs = dT_loc,
      eb = s.eb,
      κ_next, decay_1way, decay_2way
    )
  end

  km_out = info_ref.km
  sols = nothing
  info_ref = nothing
  return errs, km_out
end

function warmup(;
  Lf = 15.0,
  msh = 1.5,
  h_sub = 2.0,
  H = 10.0,
  L = 10.0,
  bc_case = :free,
  order::Int = 2,
  degree::Int = 2 * order,
  degree_rad::Int = 10 * order,
)
 evaluate_fixed_Lf(
    Lf, [1];
    msh, h_sub, H, L, bc_case, order,
    degree, degree_rad, M_ref=3
  )
  return nothing
end

function run_study(;
  msh_list = [0.1, 0.25],
  h_sub = 2.0,
  H = 10.0,
  L = 10.0,
  bc_case = :free,
  order::Int = 2,
  degree::Int = 2 * order,
  degree_rad::Int = 10 * order,
  M_sweep = [1, 3, 5, 10, 15],
  M_ref::Int = 25,
  Lf_sweep = [15.0, 11.0, 10.5],
  output_dir = "./results/2d_radiation_convergence"
)
  mkpath(output_dir)

  errs_by_msh = Dict{Float64, Dict{Tuple{Float64, Int}, Any}}()
  km_all = nothing

  for msh in msh_list
    same_mesh_errs = Dict{Tuple{Float64, Int}, Any}()
    for Lf in Lf_sweep
      errs_lf, km_lf = evaluate_fixed_Lf(
        Lf, M_sweep;
        msh=msh, h_sub=h_sub, H=H, L=L, bc_case=bc_case, order=order,
        degree=degree, degree_rad=degree_rad,
        M_ref=M_ref
      )
      merge!(same_mesh_errs, errs_lf)
      if km_all === nothing || length(km_lf) > length(km_all)
        km_all = km_lf
      end
    end
    errs_by_msh[msh] = same_mesh_errs
  end

  save_and_print_study(output_dir, msh_list, Lf_sweep, M_sweep, L, errs_by_msh, km_all)
  plot_study(output_dir, msh_list, Lf_sweep, M_sweep, errs_by_msh)
  return (; errs_by_msh, km_all)
end

function save_and_print_study(output_dir, msh_list, Lf_sweep, M_sweep, L, errs_by_msh, km_all)
  mkpath(output_dir)
  s1_path = "$output_dir/study1_mode_convergence_same_mesh.csv"
  open(s1_path, "w") do io
    println(io, "msh,Lf,DeltaL,M,M_ref,phi_L2_abs,phi_H1_abs,w_L2_abs,w_H1_abs,w_H2_abs,dR_abs,dT_abs,energy_bal,kappa_next,decay_1way,decay_2way")
    for msh in msh_list
      same_mesh_errs = errs_by_msh[msh]
      for Lf in Lf_sweep
        for M in M_sweep
          e = same_mesh_errs[(Lf, M)]
          println(io, join([
            msh, e.Lf, e.ΔL, e.M, e.M_ref,
            e.φ_L2_abs, e.φ_H1_abs,
            e.w_L2_abs, e.w_H1_abs, e.w_H2_abs,
            e.dR_abs, e.dT_abs,
            e.eb, e.κ_next, e.decay_1way, e.decay_2way
          ], ","))
        end
      end
    end
  end

  if km_all !== nothing
    km_path = "$output_dir/dispersion_roots.csv"
    open(km_path, "w") do io
      println(io, "mode_index_0based,real_k,imag_k")
      for (i, kval) in enumerate(km_all)
        println(io, "$(i - 1),$(real(kval)),$(imag(kval))")
      end
    end
  end
end

function _plot_study_fixed_Lf(
  output_dir, filename, msh_list, M_sweep, errs_by_msh;
  Lf_fixed::Float64 = 15.0, ax_width=390, ax_height=300
)
  msh_panels = filter(h -> haskey(errs_by_msh, h), msh_list)
  metrics_p1 = [
    (:φ_L2_abs, L"\|\varphi_M - \varphi_{\mathrm{ref}}\|_{L^2(\Omega)}", :circle,    :solid),
    (:φ_H1_abs, L"\|\varphi_M - \varphi_{\mathrm{ref}}\|_{H^1(\Omega)}", :rect,      :solid),
    (:w_L2_abs, L"\|w_M - w_{\mathrm{ref}}\|_{L^2(\Gamma)}",             :utriangle, :dash),
    (:w_H1_abs, L"\|w_M - w_{\mathrm{ref}}\|_{H^1(\Gamma)}",             :diamond,   :dash),
    (:w_H2_abs, L"\|w_M - w_{\mathrm{ref}}\|_{H^2(\Gamma)}",             :star5,     :dot),
  ]

  fig_out = with_theme(theme_latexfonts()) do
    fig = Figure(fontsize=24, figure_padding=16)
    axes = Axis[]
    y_min = Inf
    y_max = 0.0

    for (col, msh) in enumerate(msh_panels)
      same_mesh_errs = errs_by_msh[msh]
      ax = Axis(
        fig[1, col];
        width = ax_width,
        height = ax_height,
        title = L"h = %$(msh)",
        titlesize = 26,
        xlabel = L"\text{Number of modes } M",
        ylabel = col == 1 ? "Error" : "",
        xlabelsize = 24,
        ylabelsize = 24,
        xticklabelsize = 21,
        yticklabelsize = 21,
        yticklabelsvisible = (col == 1),
        spinewidth = 1.4,
        xtickwidth = 1.3,
        ytickwidth = 1.3,
        yscale = log10,
        xticks = M_sweep,
        xgridvisible = true, ygridvisible = true, yminorgridvisible = true,
        yminorticks = IntervalsBetween(9),
      )
      for (k, lbl, mk, ls) in metrics_p1
        ys = [max(getfield(same_mesh_errs[(Lf_fixed, M)], k), 1e-16) for M in M_sweep]
        y_min = min(y_min, minimum(ys))
        y_max = max(y_max, maximum(ys))
        scatterlines!(ax, M_sweep, ys; label=lbl, marker=mk, markersize=14, linestyle=ls, linewidth=3.5)
      end
      push!(axes, ax)
    end

    if length(axes) > 1
      linkyaxes!(axes...)
    end
    ylims!(axes[1], min(3e-12, y_min / 3), max(5e-3, y_max * 3))

    Legend(
      fig[2, 1:length(axes)], axes[1];
      nbanks = 2,
      orientation = :horizontal,
      labelsize = 22,
      framevisible = false,
      halign = :center,
      valign = :top,
      tellheight = true,
      tellwidth = true,
      colgap = 22,
      rowgap = 12,
      patchsize = (48, 22),
    )

    colgap!(fig.layout, 26)
    rowgap!(fig.layout, 24)
    resize_to_layout!(fig)
    fig
  end
  save("$output_dir/$filename", fig_out, px_per_unit=4)
end

function _plot_study_varying_Lf(
  output_dir, filename, msh_list, Lf_sweep, M_sweep, errs_by_msh;
  ax_width=390, ax_height=300
)
  msh_panels = filter(h -> haskey(errs_by_msh, h), msh_list)
  Lf_show_list = [15.0, 11.0, 10.5]
  markers = [:circle, :rect, :utriangle]
  linestyles = [:solid, :dash, :dot]

  fig_out = with_theme(theme_latexfonts()) do
    fig = Figure(fontsize=24, figure_padding=16)
    axes = Axis[]
    y_min = Inf
    y_max = 0.0

    for (col, msh) in enumerate(msh_panels)
      same_mesh_errs = errs_by_msh[msh]
      ax = Axis(
        fig[1, col];
        width = ax_width,
        height = ax_height,
        title = L"h = %$(msh)",
        titlesize = 26,
        xlabel = L"\text{Number of modes } M",
        ylabel = col == 1 ? L"\|\varphi_M - \varphi_{\mathrm{ref}}\|_{L^2(\Omega)}" : "",
        xlabelsize = 24,
        ylabelsize = 24,
        xticklabelsize = 21,
        yticklabelsize = 21,
        yticklabelsvisible = (col == 1),
        spinewidth = 1.4,
        xtickwidth = 1.3,
        ytickwidth = 1.3,
        yscale = log10,
        xticks = M_sweep,
        xgridvisible = true, ygridvisible = true, yminorgridvisible = true,
        yminorticks = IntervalsBetween(9),
      )
      for (i, Lf) in enumerate(Lf_show_list)
        Lf ∈ Lf_sweep || continue
        haskey(same_mesh_errs, (Lf, M_sweep[1])) || continue
        ys = [max(same_mesh_errs[(Lf, M)].φ_L2_abs, 1e-16) for M in M_sweep]
        y_min = min(y_min, minimum(ys))
        y_max = max(y_max, maximum(ys))
        Lf_str = isinteger(Lf) ? string(Int(Lf)) : string(Lf)
        lbl = L"L_f = %$(Lf_str)\text{ m}"
        scatterlines!(ax, M_sweep, ys; label=lbl, marker=markers[i], linestyle=linestyles[i], markersize=14, linewidth=3.5)
      end
      push!(axes, ax)
    end

    if length(axes) > 1
      linkyaxes!(axes...)
    end
    ylims!(axes[1], min(3e-9, y_min / 3), max(1e-2, y_max * 3))

    Legend(
      fig[2, 1:length(axes)], axes[1];
      orientation = :horizontal,
      labelsize = 22,
      framevisible = false,
      halign = :center,
      valign = :top,
      tellheight = true,
      tellwidth = true,
      colgap = 28,
      rowgap = 12,
      patchsize = (48, 22),
    )

    colgap!(fig.layout, 26)
    rowgap!(fig.layout, 24)
    resize_to_layout!(fig)
    fig
  end
  save("$output_dir/$filename", fig_out, px_per_unit=4)
end

function plot_study(output_dir, msh_list, Lf_sweep, M_sweep, errs_by_msh; ax_width=390, ax_height=300)
  mkpath(output_dir)
  _plot_study_fixed_Lf(output_dir, "study1_mode_convergence_fixed_Lf.png", msh_list, M_sweep, errs_by_msh;
                        ax_width, ax_height)
  _plot_study_varying_Lf(output_dir, "study1_mode_convergence_varying_Lf.png", msh_list, Lf_sweep, M_sweep, errs_by_msh;
                          ax_width, ax_height)
end

function read_study_csv(path::String)
  s1_data, s1_hdr = readdlm(path, ',', header=true)
  c1 = Dict(strip(s1_hdr[j]) => j for j in 1:size(s1_hdr, 2))
  has_msh = haskey(c1, "msh")
  errs_by_msh = Dict{Float64, Dict{Tuple{Float64, Int}, Any}}()
  msh_set = Float64[]
  Lf_set = Float64[]
  M_set = Int[]
  for i in 1:size(s1_data, 1)
    msh = has_msh ? Float64(s1_data[i, c1["msh"]]) : 0.1
    Lf = Float64(s1_data[i, c1["Lf"]])
    M = Int(round(Float64(s1_data[i, c1["M"]])))
    msh ∈ msh_set || push!(msh_set, msh)
    Lf ∈ Lf_set || push!(Lf_set, Lf)
    M ∈ M_set || push!(M_set, M)
    same_mesh_errs = get!(errs_by_msh, msh) do
      Dict{Tuple{Float64, Int}, Any}()
    end
    same_mesh_errs[(Lf, M)] = (;
      msh, Lf, ΔL=Float64(s1_data[i, c1["DeltaL"]]), M, M_ref=Int(round(Float64(s1_data[i, c1["M_ref"]]))),
      φ_L2_abs=Float64(s1_data[i, c1["phi_L2_abs"]]),
      φ_H1_abs=Float64(s1_data[i, c1["phi_H1_abs"]]),
      w_L2_abs=Float64(s1_data[i, c1["w_L2_abs"]]),
      w_H1_abs=Float64(s1_data[i, c1["w_H1_abs"]]),
      w_H2_abs=Float64(s1_data[i, c1["w_H2_abs"]]),
      dR_abs=Float64(s1_data[i, c1["dR_abs"]]),
      dT_abs=Float64(s1_data[i, c1["dT_abs"]]),
      eb=Float64(s1_data[i, c1["energy_bal"]]),
      κ_next=Float64(s1_data[i, c1["kappa_next"]]),
      decay_1way=Float64(s1_data[i, c1["decay_1way"]]),
      decay_2way=Float64(s1_data[i, c1["decay_2way"]]),
    )
  end
  return msh_set, Lf_set, sort(M_set), errs_by_msh
end

function replot_from_csv(; output_dir = "./results/2d_radiation_convergence")
  msh_set, Lf_set, M_set, errs_by_msh = read_study_csv("$output_dir/study1_mode_convergence_same_mesh.csv")
  plot_study(output_dir, msh_set, Lf_set, M_set, errs_by_msh)
end

warmup()
run_study()
# replot_from_csv()