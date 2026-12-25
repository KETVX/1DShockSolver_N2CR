function RadiPro=Load_Radiative_processes(filename)

    %%%%%%%%%%%%%%%%%% Bound-bound transition %%%%%%%%%%%%%%%%%%%
    RadiPro.N_BB=load([filename '/N_BB.dat']);
    RadiPro.Np_BB=load([filename '/Np_BB.dat']);
    RadiPro.N2_FP_BB=readmatrix([filename '/N2_First-positive_Einstein coefficients.csv']);
    RadiPro.N2_SP_BB=readmatrix([filename '/N2_Second-positive_Einstein coefficients.csv']);
    RadiPro.N2_VK_BB=readmatrix([filename '/N2_Vegard-Kaplan_Einstein coefficients.csv']);
    RadiPro.N2_WB_BB=readmatrix([filename '/N2_Wu-Benesch_Einstein coefficients.csv']);
    RadiPro.N2_IR_BB=readmatrix([filename '/N2_IR afterglow_Einstein coefficients.csv']);
    RadiPro.N2_LBH_BB=readmatrix([filename '/N2_Lyman-Birge-Hopfield_Einstein coefficients.csv']);
    RadiPro.N2p_FN_BB=readmatrix([filename '/N2+_First-negative_Einstein coefficients.csv']);
    RadiPro.N2p_SN_BB=readmatrix([filename '/N2+_Second-negative_Einstein coefficients.csv']);
    RadiPro.N2p_Me_BB=readmatrix([filename '/N2+_Meinel_Einstein coefficients.csv']);
end