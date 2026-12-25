function Gas=Boltzmann_all(Gas,SpecData)

    % N2 electronic
    Bolt_frac=Boltzmann_allocation2(Gas.Ttr(1),Gas.Tv_avg(1),Gas.Tv_avg(1),Gas.Te(1),...
        SpecData.vib_lad_N2,SpecData.elc_lad_N2,'N2_electronic');
    Gas.Mof_N2elc(1,:)=Gas.MolfSp(1,1).*Bolt_frac;
    
    % N2 vibration
    % Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv(1),Te(1),vib_lad_N2,elc_lad_N2,'N2_vibrational');
    Bolt_frac=Boltzmann_allocation(Gas.Tv_avg(1),SpecData.vib_lad_N2);
    Gas.Mof_N2vib(1,:)=Gas.Mof_N2elc(1,1)*Bolt_frac;
    
    % N electronic
    Bolt_frac=Boltzmann_allocation2(Gas.Ttr(1),Gas.Tv_avg(1),Gas.Tv_avg(1),Gas.Te(1),...
        SpecData.vib_lad_N2,SpecData.elc_lad_N,'A_electronic');
    Gas.Mof_Nelc(1,:)=Gas.MolfSp(1,2).*Bolt_frac;
    
    % N2+ electronic
    Bolt_frac=Boltzmann_allocation2(Gas.Ttr(1),Gas.Tv_avg(1),Gas.Tv_avg(1),Gas.Te(1),...
        SpecData.vib_lad_N2,SpecData.elc_lad_N2p,'N2p_electronic');
    Gas.Mof_N2pelc(1,:)=Gas.MolfSp(1,3).*Bolt_frac;
    
    % N+ electronic
    Bolt_frac=Boltzmann_allocation2(Gas.Ttr(1),Gas.Tv_avg(1),Gas.Tv_avg(1),Gas.Te(1),...
        SpecData.vib_lad_N2,SpecData.elc_lad_Np,'A_electronic');
    Gas.Mof_Npelc(1,:)=Gas.MolfSp(1,4).*Bolt_frac;
    
    % electron
    Gas.Mof_e(1)=Gas.MolfSp(1,Gas.nSp);
end
