function Gas=Allocate_variables(SD,n)

    % size: (n+1,1)
    marco_var = {'Den','Denh','Dene','Ttr','Tv_avg','Tv_lsl','Te','P','Ph','Pe',...
             'U','H','M','E0','Etrh','Eve','Hh0','He0','UHh0','UHe0','QR',...
             'Sor_e_N2Ion','Sor_e_NIon','Sor_e_ET', 'Sor_e_DR', 'Sor_e_CE'};
    Gas = struct();
    Gas.nSp=SD.nSp;
    Gas.molwSp=[0.0280134, 0.0140067, 0.0280129, 0.0140062, 0.0005486e-3]; %kg/mol
    Gas.NA=6.02214076e23; 
    Gas.kb= 1.380649e-23; % J/K
    Gas.Runi=Gas.NA*Gas.kb; % J/mol/K
    Gas.RSp=Gas.Runi./Gas.molwSp;

    for i = 1:numel(marco_var)
        Gas.(marco_var{i}) = zeros(n+1,1,'double');
    end
    
    % size: (n+1,nSp)
    spe_var = {'DenSp','MasfSp','MolfSp','MolSp','NumSp','T_elc_lsl','T_elc_avg'};
    for i = 1:numel(spe_var)
        Gas.(spe_var{i}) = zeros(n+1,SD.nSp,'double');
    end
    Gas.T_N2exclev = zeros(n+1, size(SD.elc_lad_N2,1), 'double');
    Gas.T_N2pexclev= zeros(n+1, size(SD.elc_lad_N2p,1), 'double');
    
    N2_vib = {'Den_N2vib','Maf_N2vib','Mof_N2vib','Mol_N2vib','Num_N2vib'};
    for i = 1:numel(N2_vib)
        Gas.(N2_vib{i}) = zeros(n+1,SD.nl_vib_N2,'double');
    end

    N2_elc = {'Den_N2elc','Maf_N2elc','Mof_N2elc','Mol_N2elc','Num_N2elc','T_N2elc'};
    for i = 1:numel(N2_elc)
        Gas.(N2_elc{i}) = zeros(n+1,SD.nl_elc_N2,'double');
    end
    
    N_elc = {'Den_Nelc','Maf_Nelc','Mof_Nelc','Mol_Nelc','Num_Nelc'};
    for i = 1:numel(N_elc)
        Gas.(N_elc{i}) = zeros(n+1,SD.nl_elc_N,'double');
    end
    
    N2p_elc = {'Den_N2pelc','Maf_N2pelc','Mof_N2pelc','Mol_N2pelc','Num_N2pelc','T_N2pelc'};
    for i = 1:numel(N2p_elc)
        Gas.(N2p_elc{i}) = zeros(n+1,SD.nl_elc_N2p,'double');
    end
    
    Np_elc = {'Den_Npelc','Maf_Npelc','Mof_Npelc','Mol_Npelc','Num_Npelc'};
    for i = 1:numel(Np_elc)
        Gas.(Np_elc{i}) = zeros(n+1,SD.nl_elc_Np,'double');
    end
    
    elctron = {'Den_e','Maf_e','Mof_e','Mol_e','Num_e'};
    for i = 1:numel(elctron)
        Gas.(elctron{i}) = zeros(n+1,1,'double');
    end
end