function Gas=Update_gas(Gas,SD,i)

    NA=6.02214076e23; kb= 1.380649e-23; % J/K

    Mol_total=sum(Gas.MolSp(i,:));
    % mole, mole/m3
    Gas.Mol_N2vib(i,:) = Gas.Mof_N2vib(i,:).*Mol_total;
    Gas.Mol_N2elc(i,:) = Gas.Mof_N2elc(i,:).*Mol_total;
    Gas.Mol_Nelc(i,:)  = Gas.Mof_Nelc(i,:).*Mol_total;
    Gas.Mol_N2pelc(i,:)= Gas.Mof_N2pelc(i,:).*Mol_total;
    Gas.Mol_Npelc(i,:) = Gas.Mof_Npelc(i,:).*Mol_total;
    Gas.Mol_e(i)       = Gas.Mof_e(i).*Mol_total;
    
    % number density,  1/m3
    
    Gas.Num_N2elc(i,:) = Gas.Mol_N2elc(i,:).*NA;
    Gas.Num_N2vib(i,:) = Gas.Mol_N2vib(i,:).*NA;
    Gas.Num_Nelc(i,:)  = Gas.Mol_Nelc(i,:).*NA;
    Gas.Num_N2pelc(i,:)= Gas.Mol_N2pelc(i,:).*NA;
    Gas.Num_Npelc(i,:) = Gas.Mol_Npelc(i,:).*NA;
    Gas.Num_e(i)       = Gas.Mol_e(i).*NA;
    Gas.NumSp(i,:) = [sum(Gas.Num_N2elc(i,:)), sum(Gas.Num_Nelc(i,:)), sum(Gas.Num_N2pelc(i,:)), sum(Gas.Num_Npelc(i,:)), Gas.Num_e(i);];

    %%% initial valve
    Gas.DenSp(i,:)= Gas.MolSp(i,:).*Gas.molwSp;
    Gas.Denh(i)   = sum(Gas.DenSp(i,1:Gas.nSp-1));
    Gas.Ph(i)     = kb*Gas.Ttr(i)*sum(Gas.NumSp(i,1:Gas.nSp-1));

    Gas.Eve(i)    = calc_Eve(Gas.Tv_avg(i),Gas.Mol_N2vib(i,:)',Gas.Mol_N2elc(i,:)',Gas.Mol_Nelc(i,:)',Gas.Mol_N2pelc(i,:)',Gas.Mol_Npelc(i,:)',...
                        SD.vib_lad_N2,SD.elc_lad_N2,SD.elc_lad_N,SD.elc_lad_N2p,SD.elc_lad_Np); % J/m3
    Gas.Etrh(i)   = calc_Etrh(Gas.DenSp(i,:)',Gas.Ttr(i));
    Gas.Hh0(i)    = calc_Hh0(Gas.DenSp(i,:)',Gas.Ttr(i),Gas.Tv_avg(i),Gas.U(i),...
                        Gas.Mol_N2vib(i,:)',Gas.Mol_N2elc(i,:)',Gas.Mol_Nelc(i,:)',Gas.Mol_N2pelc(i,:)',Gas.Mol_Npelc(i,:)',...
                        SD.vib_lad_N2,SD.elc_lad_N2,SD.elc_lad_N,SD.elc_lad_N2p,SD.elc_lad_Np);

%     Gas.Eve(i)    = calc_Eve(Gas,SD); % J/m3
%     Gas.Etrh(i)   = calc_Etrh(Gas.DenSp(i,:),Gas.Ttr(i));
%     Gas.Hh0(i)    = calc_Hh0(Gas,SD);
    Gas.UHh0(i)   = Gas.U(i)*Gas.Hh0(i);
    Gas.Dene(i)   = Gas.DenSp(i,Gas.nSp);
    Gas.Pe(i)     = Gas.NumSp(i,Gas.nSp)*kb*Gas.Te(i);
    Gas.He0(i)    = (3/2*Gas.Num_e(i)*kb*Gas.Te(i) + Gas.Num_e(i)*kb*Gas.Te(i) +...
                    Gas.Dene(i)*Gas.U(i)*Gas.U(i)/2);
    Gas.UHe0(i)   = Gas.U(i)*Gas.He0(i);
    Gas.P(i)      = Gas.Ph(i)+Gas.Pe(i);
    % Moms = Dens*Us*Us+Ps; % Momentum conservation
    Gas.Moms      = sum(Gas.DenSp(i,1:Gas.nSp-1).*Gas.RSp(1:Gas.nSp-1).*Gas.Ttr(i)) +...
                    Gas.DenSp(i,Gas.nSp)*Gas.RSp(Gas.nSp)*Gas.Te(i) +sum(Gas.DenSp(i,:))*Gas.U(i)*Gas.U(i);

    %------------------- get characteristic temperature (average energy method) --------------%
    if i==1
        Gas.T_elc_avg(i,:)=Gas.Te(i);
        [Gas.Tv_avg(i), Gas.T_elc_avg(i,:), Gas.T_N2elc(i,:), Gas.T_N2pelc(i,:)]=...
            get_Temp_avg(Gas.Ttr(i),Gas.Tv_avg(i),Gas.T_elc_avg(i,:),Gas.Tv_avg(i),Gas.Te(i),...
            SD.vib_lad_N2,SD.elc_lad_N2,SD.elc_lad_N,SD.elc_lad_N2p,SD.elc_lad_Np,...
            Gas.Mol_N2vib(i,:)',Gas.Mol_N2elc(i,:)',Gas.Mol_Nelc(i,:)',Gas.Mol_N2pelc(i,:)',Gas.Mol_Npelc(i,:)');
    else
        [Gas.Tv_avg(i), Gas.T_elc_avg(i,:), Gas.T_N2elc(i,:), Gas.T_N2pelc(i,:)]=...
            get_Temp_avg(Gas.Ttr(i),Gas.Tv_avg(i),Gas.T_elc_avg(i-1,:),Gas.Tv_avg(i-1),Gas.Te(i-1),...
            SD.vib_lad_N2,SD.elc_lad_N2,SD.elc_lad_N,SD.elc_lad_N2p,SD.elc_lad_Np,...
            Gas.Mol_N2vib(i,:)',Gas.Mol_N2elc(i,:)',Gas.Mol_Nelc(i,:)',Gas.Mol_N2pelc(i,:)',Gas.Mol_Npelc(i,:)');
    end
end
