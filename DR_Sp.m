function [Sor_N2vib_DR, Sor_N2_DR, Sor_N_DR, Sor_N2p_DR, Sor_Np_DR, Sor_e_DR, WAe_DR] = DR_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,num_Npelc, ...% products
                                   par_e,numSp,massSp,U)
    kb= 1.380649e-23;

    Rates=[
            %%%%%%%%%%%%%% N2p(i) + e → N(M) + N(N) %%%%%%%%%%%%%%%%%%

%             % N2p(X) + e    →  N(S) +  N(D) % 2010 Starik
%               3   1    5   1   2   1   2   2   4.51e-17*1e-6    -0.38   0      2   0 0 0 0;
% 
%             % N2p(X) + e    →  N(S) +  N(P) 
%               3   1    5   1   2   1   2   3   5.01e-17*1e-6    -0.38   0      2   0 0 0 0;
% 
%             % N2p(X) + e    →  N(S) +  N(S) 
% %               3   1    5   1   2   1   2   1   1.82e-20*1e-6    -0.93   196    2   1.57e-8*1e-6   1.38   66300   2
%               3   1    5   1   2   1   2   1   1.82e-20*1e-6    -0.93   196    2   0 0 0 0
%               
            % N2p(X) + e    →  N(S) +  N(D) % Peterson
              3   1    5   1   2   1   2   2   3.58e-13    -0.3   0      2   0 0 0 0;

            % N2p(X) + e    →  N(S) +  N(P) 
              3   1    5   1   2   1   2   3   1.07e-13    -0.3   0      2   0 0 0 0;

            % N2p(X) + e    →  N(D) +  N(D) 
              3   1    5   1   2   2   2   2   5.04e-13    -0.3   0    2   0 0 0 0
              ];

    [Sor_N2vib_DR, Sor_N2_DR, Sor_N_DR, Sor_N2p_DR, Sor_Np_DR, Sor_e_DR]=Source_other(...
                                   Rates,Ttr,Tv,Te,Te, ... 
                                   E_vib_N2,par_vib_N2,num_N2vib, ...
                                   E_elc_N2,par_elc_N2,num_N2elc,...
                                   E_elc_N,par_elc_N,num_Nelc,...
                                   E_elc_N2p,par_elc_N2p,num_N2pelc, ...
                                   E_elc_Np,par_elc_Np,num_Npelc, ...
                                   par_e,numSp);

    e_electron= 3/2*kb*Te + kb*Te + massSp(5)*U*U/2; % J/particle
    c = 2.99792458e10; % cm/s    
    h = 6.62607e-34;  % J/HZ
    WejN2   =  E_elc_N2p(:,9)*c*h;
    Ev_N2p=(1./(exp(WejN2/kb/Tv)-1)).*WejN2; %

%     Ev_N2p=zeros(size(E_elc_N2p,1),1);
%     cmntoJ=1.986e-23; % 1 cm-1
%     for i=1:size(E_elc_N2p,1)
%         vmax=E_elc_N2p(i,7);
%         Y=[E_elc_N2p(i,9); E_elc_N2p(i,10); E_elc_N2p(i,11); E_elc_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2p=exp(-Ev./kb/Tv);
%         Qvib_total=sum(exp(-Ev./kb/Tv));
%         Ev_N2p(i)=sum(Ev.*Qvib_N2p/Qvib_total); % J/particle
%     end

    WAe_DR=sum(Sor_N_DR.*E_elc_N(:,1)) + sum(Sor_N2p_DR.*(E_elc_N2p(:,1)+Ev_N2p))...
               - Sor_e_DR*(kb*Te + massSp(5)*U*U/2);

end


