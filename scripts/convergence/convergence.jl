using CairoMakie, DelimitedFiles
using Gridap, Gridap.Adaptivity, Gridap.Geometry, Gridap.ReferenceFEs, Gridap.FESpaces, Gridap.CellData
using Wegert_et_al_2026_SubFEM
import Wegert_et_al_2026_SubFEM: mesh_2d, solve_submerged_plate_2d, prolong_w

function build_nested_meshes(;
  msh = 0.4,
  h = 2.0,
  n_levels::Int = 5,
  kwargs...
)
  base = mesh_2d(; msh_bottom=msh, msh_surface=msh, msh_plate=msh, h, kwargs...)
  models = DiscreteModel[base]
  for _ in 2:n_levels
    push!(models, refine(models[end]))
  end
  return models
end

function compute_norms(φ, w, dΩ, dΓ; tips=((-10.0, -2.0), (10.0, -2.0)), r_tip=1.0)
  p1, p2 = tips
  near_tip((x, z),) = ((x - p1[1])^2 + (z - p1[2])^2 < r_tip^2 ||
                       (x - p2[1])^2 + (z - p2[2])^2 < r_tip^2) ? 1.0 : 0.0
  far_tip((x, z),) = 1.0 - near_tip((x, z))

  return (;
    φ_L2      = sqrt(max(real(sum(∫(abs2(φ))dΩ)), 0.0)),
    φ_H1_semi = sqrt(max(real(sum(∫(conj(∇(φ)) ⋅ ∇(φ))dΩ)), 0.0)),
    φ_H1_tip  = sqrt(max(real(sum(∫(near_tip * (conj(∇(φ)) ⋅ ∇(φ)))dΩ)), 0.0)),
    φ_H1_far  = sqrt(max(real(sum(∫(far_tip  * (conj(∇(φ)) ⋅ ∇(φ)))dΩ)), 0.0)),
    w_L2      = sqrt(max(real(sum(∫(abs2(w))dΓ)), 0.0)),
    w_H1_semi = sqrt(max(real(sum(∫(conj(∇(w)) ⋅ ∇(w))dΓ)), 0.0)),
    w_H2_semi = sqrt(max(real(sum(∫(abs2(Δ(w)))dΓ)), 0.0)),
  )
end

const metrics = (:φ_L2, :φ_H1_semi, :φ_H1_tip, :φ_H1_far, :w_L2, :w_H1_semi, :w_H2_semi)

compute_rates(hs, errs) = [i == 1 ? NaN : log(errs[i - 1] / errs[i]) / log(hs[i - 1] / hs[i]) for i in eachindex(errs)]

function save_csv(path, hs, h_plates, ncells, ndofs, errs_dict)
  header = vcat(["h_mean", "h_plate", "ncells", "ndofs"],
                reduce(vcat, [[string(k), string(k, "_eoc")] for k in metrics]))
  cols = Any[hs, h_plates, ncells, ndofs]
  for k in metrics
    push!(cols, errs_dict[k], compute_rates(hs, errs_dict[k]))
  end
  open(path, "w") do io
    println(io, join(header, ","))
    for i in eachindex(hs)
      println(io, join((c[i] for c in cols), ","))
    end
  end
end

function run_convergence_study(;
  bc_cases = (:free, :simply_supported, :clamped),
  msh = 0.4,
  h_sub = 2.0,
  n_levels::Int = 5,
  order::Int = 2,
  M::Int = 5,
  r_tip = 1.0,
  output_dir = "./results/2d_convergence"
)
  mkpath(output_dir)
  models = build_nested_meshes(; msh, h=h_sub, n_levels)
  Ω_ref = Triangulation(models[n_levels])
  dΩ_ref = Measure(Ω_ref, 2 * order)

  tips = ((-10.0, -h_sub), (10.0, -h_sub))
  all_results = Dict{Symbol, Any}()

  for bc_case in bc_cases
    error_ref = Dict(k => Float64[] for k in metrics)
    hs_c, hp_c, nc_c, nd_c = Float64[], Float64[], Int[], Int[]
    φ_coarse = Vector{Any}(undef, n_levels - 1)
    w_coarse = Vector{Any}(undef, n_levels - 1)
    Γ_coarse = Vector{Any}(undef, n_levels - 1)

    for l in 1:n_levels
      model_l = models[l] isa AdaptedDiscreteModel ? get_model(models[l]) : models[l]
      φh, wh, _, _, _, info = solve_submerged_plate_2d(;
        model=model_l, bc_case, order, M, write_output=false
      )

      if l < n_levels
        φ_coarse[l] = φh
        w_coarse[l] = wh
        Γ_coarse[l] = info.Γ
        push!(hs_c, info.h_mean)
        push!(hp_c, info.h_plate)
        push!(nc_c, info.ncells)
        push!(nd_c, info.ndofs)
      else
        for lc in 1:(n_levels - 1)
          φ_prol = φ_coarse[lc]
          for lf in (lc + 1):n_levels
            φ_prol = change_domain(φ_prol, Triangulation(models[lf]), ReferenceDomain())
          end
          w_prol = prolong_w(w_coarse[lc], Γ_coarse[lc], info.R_sp, info.Γ; order)

          dn = compute_norms(φ_prol - φh, w_prol - wh, dΩ_ref, info.dΓ; tips, r_tip)
          for k in metrics
            push!(error_ref[k], getfield(dn, k))
          end
        end
      end
    end

    save_csv("$output_dir/errors_ref_$(bc_case).csv", hs_c, hp_c, nc_c, nd_c, error_ref)
    all_results[bc_case] = (; hs_c, hp_c, nc_c, nd_c, error_ref)
  end

  plot_convergence(all_results; bc_cases, r_tip, output_dir)
  return all_results
end

function _add_slope_guide!(ax, x0, x1, y0, p, lbl)
  ys = [y0, y0 * (x1 / x0)^p]
  lines!(ax, [x0, x1], ys; color=:gray25, linestyle=:dashdot, linewidth=2.5)
  text!(ax, x1 * 1.07, ys[2]; text=lbl, fontsize=24, color=:gray20, align=(:left, :center))
end

function plot_convergence(
  all_results;
  bc_cases = (:free, :simply_supported, :clamped),
  r_tip = 1.0,
  output_dir = "./results/2d_convergence"
)
  bc_titles = Dict(:free => "Free ends", :simply_supported => "Simply supported", :clamped => "Clamped")

  function build_plot(specs, ylabel, guides_fn, filename; ax_width=380, ax_height=310, legend_nbanks=1)
    fig = with_theme(theme_latexfonts()) do
      fig = Figure(fontsize=28, figure_padding=16)

      axes = Axis[]
      for (idx, bc) in enumerate(bc_cases)
        show_ylabel = (idx == 1)
        res = all_results[bc]
        hs, errs = res.hp_c, res.error_ref
        ax = Axis(
          fig[1, idx];
          width = ax_width,
          height = ax_height,
          title = bc_titles[bc],
          titlesize = 30,
          xlabel = L"h",
          ylabel = show_ylabel ? ylabel : "",
          xlabelsize = 28,
          ylabelsize = 28,
          xticklabelsize = 24,
          yticklabelsize = 24,
          yticklabelsvisible = show_ylabel,
          spinewidth = 1.6,
          xtickwidth = 1.5,
          ytickwidth = 1.5,
          xscale = log10,
          yscale = log10,
          xgridvisible = true, ygridvisible = true,
          xminorgridvisible = true, yminorgridvisible = true,
          xminorticks = IntervalsBetween(9), yminorticks = IntervalsBetween(9),
        )
        push!(axes, ax)
        for (k, lbl, mk, ls) in specs
          scatterlines!(ax, hs, errs[k]; label=lbl, marker=mk, markersize=17, linestyle=ls, linewidth=4.5)
        end
        guides_fn(ax, hs, errs)
      end
      linkaxes!(axes...)

      Legend(
        fig[2, 1:length(axes)], axes[1];
        nbanks = legend_nbanks,
        orientation = :horizontal,
        labelsize = 26,
        framevisible = false,
        halign = :center,
        valign = :top,
        tellheight = true,
        tellwidth = false,
        colgap = 28,
        rowgap = 12,
        patchsize = (56, 24),
      )
      colgap!(fig.layout, 22)
      rowgap!(fig.layout, 20)
      resize_to_layout!(fig)
      fig
    end
    save("$output_dir/$filename", fig, px_per_unit=4)
  end

  specs_ref = [
    (:φ_L2,      L"\|\varphi_h - \varphi_{\mathrm{ref}}\|_{L^2(\Omega)}", :circle,    :solid),
    (:φ_H1_semi, L"|\varphi_h - \varphi_{\mathrm{ref}}|_{H^1(\Omega)}", :rect,      :solid),
    (:w_L2,      L"\|w_h - w_{\mathrm{ref}}\|_{L^2(\Gamma)}",             :utriangle, :dash),
    (:w_H1_semi, L"|w_h - w_{\mathrm{ref}}|_{H^1(\Gamma)}",             :diamond,   :dash),
    (:w_H2_semi, L"|w_h - w_{\mathrm{ref}}|_{H^2(\Gamma)}",             :star5,     :dot),
  ]
  build_plot(
    specs_ref, "Error",
    (ax, hs, errs) -> begin
      idx1 = max(1, length(hs) - 2)
      x0, x1 = hs[end], hs[idx1]
      y_top = maximum(errs[k][end] for (k, _, _, _) in specs_ref)
      y_bot_0 = minimum(errs[k][end] for (k, _, _, _) in specs_ref)
      y_bot_1 = minimum(errs[k][idx1] for (k, _, _, _) in specs_ref)
      y0_h2 = min(y_bot_0 * 0.28, y_bot_1 * 0.45 / (x1 / x0)^2)
      _add_slope_guide!(ax, x0, x1, y_top * 14.0, 0.5, L"O(h^{0.5})")
      _add_slope_guide!(ax, x0, x1, y_top * 2.8,  1.0, L"O(h^{1})")
      _add_slope_guide!(ax, x0, x1, y0_h2,        2.0, L"O(h^{2})")
    end,
    "convergence_abs.png";
    legend_nbanks = 2
  )

  tip_specs_ref = [
    (:φ_H1_semi, L"|\varphi_h - \varphi_{\mathrm{ref}}|_{H^1(\Omega)}", :rect,      :solid),
    (:φ_H1_tip,  L"\text{Near plate tips } (r < %$(r_tip)\,\text{m})",    :circle,    :dash),
    (:φ_H1_far,  L"\text{Away from tips } (r \ge %$(r_tip)\,\text{m})",   :utriangle, :dot),
  ]
  build_plot(
    tip_specs_ref, "Error",
    (ax, hs, errs) -> begin
      idx1 = max(1, length(hs) - 2)
      x0, x1 = hs[end], hs[idx1]
      y_top = max(errs[:φ_H1_semi][end], errs[:φ_H1_tip][end])
      y_bot_0 = min(errs[:φ_H1_tip][end], errs[:φ_H1_far][end])
      y_bot_1 = min(errs[:φ_H1_tip][idx1], errs[:φ_H1_far][idx1])
      y0_h2 = min(y_bot_0 * 0.22, y_bot_1 * 0.42 / (x1 / x0)^2)
      _add_slope_guide!(ax, x0, x1, y_top * 8.0,  0.5, L"O(h^{0.5})")
      _add_slope_guide!(ax, x0, x1, y0_h2,        2.0, L"O(h^{2})")
    end,
    "convergence_tip_decomposition_abs.png";
    legend_nbanks = 1
  )
end

function replot_from_csv(;
  bc_cases = (:free, :simply_supported, :clamped),
  r_tip = 1.0,
  output_dir = "./results/2d_convergence"
)
  all_results = Dict{Symbol, Any}()
  for bc in bc_cases
    csv_path = "$output_dir/errors_abs_$(bc).csv"
    data, hdr = readdlm(csv_path, ',', header=true)
    cols = Dict(strip(hdr[j]) => Float64.(data[:, j]) for j in 1:size(hdr, 2))
    error_ref = Dict(k => cols[string(k)] for k in metrics)
    all_results[bc] = (; hp_c=cols["h_plate"], error_ref)
  end
  plot_convergence(all_results; bc_cases, r_tip, output_dir)
end

run_convergence_study()
# replot_from_csv()