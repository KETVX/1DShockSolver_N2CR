function Eve=calc_Eve(Tv_exc,...
                   Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                   vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np)
    
    NA=6.02214076e23;
    kb= 1.380649e-23; h=6.62607015e-34; c=3e10; % cm/s
%%%%%%%%%%%%%%%%%%%%% Vibrational energy %%%%%%%%%%%%%%%%%%%%%
    Ev_N2X=sum((vib_lad_N2(:,1)).*Mol_N2vib);

    % Boltzmann assumption for other vibrational states
    WejN2   =elc_lad_N2(:,9)*c*h;
    Ev_N2EXC= (1./(exp(WejN2/kb/Tv_exc)-1)).*Mol_N2elc*NA.*WejN2;
%     Ev_N2EXC=zeros(size(elc_lad_N2,1),1);
%     for i=1:size(elc_lad_N2,1)
%         vmax=elc_lad_N2(i,7);
%         Y=[elc_lad_N2(i,9); elc_lad_N2(i,10); elc_lad_N2(i,11); elc_lad_N2(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2=exp(-Ev./kb/Tv_exc);
%         Qvib_total=sum(exp(-Ev./kb/Tv_exc));
%         Ev_N2EXC(i)=sum(Ev.*Qvib_N2/Qvib_total).*NA.*Mol_N2elc(i); % J/m3
%     end
    Ev_N2   = Ev_N2X + sum(Ev_N2EXC(2:end));

    WejN2p   =elc_lad_N2p(:,9)*c*h;
    Ev_N2pEXC= (1./(exp(WejN2p/kb/Tv_exc)-1)).*Mol_N2pelc*NA.*WejN2p; % J/m3
%     Ev_N2pEXC=zeros(size(elc_lad_N2p,1),1);
%     for i=1:size(elc_lad_N2p,1)
%         vmax=elc_lad_N2p(i,7);
%         Y=[elc_lad_N2p(i,9); elc_lad_N2p(i,10); elc_lad_N2p(i,11); elc_lad_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2p=exp(-Ev./kb/Tv_exc);
%         Qvib_total=sum(exp(-Ev./kb/Tv_exc));
%         Ev_N2pEXC(i)=sum(Ev.*Qvib_N2p/Qvib_total).*NA.*Mol_N2pelc(i); % J/m3
%     end

    Ev=Ev_N2+sum(Ev_N2pEXC);

%%%%%%%%%%%%%%%%%%%%% Electronic energy %%%%%%%%%%%%%%%%%%%%%
    Ee_N2 = elc_lad_N2(:,1).*Mol_N2elc;
    Ee_N  = elc_lad_N(:,1).*Mol_Nelc;
    Ee_N2p= elc_lad_N2p(:,1).*Mol_N2pelc;
    Ee_Np = elc_lad_Np(:,1).*Mol_Npelc;
    Eelc    = sum(Ee_N2) + sum(Ee_N) + sum(Ee_N2p) + sum(Ee_Np);

    Eve=Ev+Eelc;
end