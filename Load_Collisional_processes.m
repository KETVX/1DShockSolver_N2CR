function CollPro=Load_Collisional_processes(filename)
    load([filename '/N2_N2_VT_DR.mat']);
    CollPro.N2_N2_VT_DR=N2_N2_VT_DR;
    load([filename '/N2_N_VT_DR.mat']);
    CollPro.N2_N_VT_DR=N2_N_VT_DR;
    load([filename '/N_e_EIE.mat']);
    CollPro.N_e_EIE=N_e_EIE;
    load([filename '/N2_e_Ve_DVe.mat']);
    CollPro.N2_e_Ve_DVe=N2_e_Ve_DVe;
end