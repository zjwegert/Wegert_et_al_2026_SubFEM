using Wegert_et_al_2026_SubFEM
import Wegert_et_al_2026_SubFEM: annulus_3d, rectangle_3d
import Wegert_et_al_2026_SubFEM: solve_submerged_plate_3d

solve_submerged_plate_3d(;model=rectangle_3d(),p=0,output_dir = "./results/3d_rect/")
solve_submerged_plate_3d(;model=rectangle_3d(;y_offset=3.0),p=0,output_dir = "./results/3d_rect_offset/")

solve_submerged_plate_3d(;model=annulus_3d(),p=0,output_dir = "./results/3d_annulus_p=0/")