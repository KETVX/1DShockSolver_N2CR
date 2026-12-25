function [Sor_N2pelc,WAe_N2p_EE]=EE_N2p(Ttr,Tv,Te, ...
         E_elc_N2p,num_N2pelc,numSp,massSp,h0, ...
         par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)
    kb= 1.380649e-23;


    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2p + N2 → N2 + N2p %%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2p_N2=[
            % 2008 Park (Arrhenius K=A*(T/6000)^n*exp(-B/T)) cm3/s
            1  2  6.97e-9*1e-6  -0.176   18063    1; 
            1  3  2.48e-9*1e-6  -0.240   41634    1; 
            2  4  8.86e-9*1e-6  -0.173   66449    1;
        
            % 1971 Flagan (Arrhenius K=A*T^n) cm3/s
%             3  1  1.9e-2*1e-6   -2.33    0        4
            ]; % 3→1 or 3→2
            %3  2  1.9e-2*1e-6  -2.33];

    [Sor_N2p_N2, ~]=Source_exc(N2p_N2,Ttr,Te,Ttr, ...
                         E_elc_N2p,par_elc_N2p,num_N2pelc,'N2p',h0,... % properties for (de)excitation species
                         0,0,0,...% properties for N2 VPR
                         numSp(1),'N2'); % properties for the collisional species



    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2p + N → N + N2p %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2p_N=[
            % 2008 Park (Arrhenius K=A*(T/6000)^n*exp(-B/T)) 
            1  2  7.26e-9*1e-6      -0.042   17131     1; 
            1  3  2.59e-9*1e-6      -0.106   40703     1;
            2  4  9.23e-9*1e-6      -0.038   65517     1];

    [Sor_N2p_N, ~]=Source_exc(N2p_N,Ttr,Te,Ttr, ...
                         E_elc_N2p,par_elc_N2p,num_N2pelc,'N2p',h0,... % properties for (de)excitation species
                         0,0,0,...% properties for N2 VPR
                         numSp(2),'N'); % properties for the collisional species

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2p + e → e + N2p %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2p_e=0;
    N2p_e=[
            % 1999 Teulet (Arrhenius K=A*T^n*exp(-B/T)) cm3/s 
            1   2   8.70e-14*1e-6   1.46   8750.3    2;
            1   3   1.52e-10*1e-6   0.75   33501.1   2;
            1   5   6.58e-09*1e-6   0.41   85038.3   2;

%             2   3   2.35e-15*1e-6   1.80   11953.0   2; % This rate makes
%             the backward rate abnormally high, then Wae_N2p grow very
%             high
            2   5   1.32e-7*1e-6    0.11   78403.3   2;
            3   5   3.86e-9*1e-6    0.34   49622.8   2
            ];

    [Sor_N2p_e, ~]=Source_exc(N2p_e,Ttr,Te,Te, ...
                         E_elc_N2p,par_elc_N2p,num_N2pelc,'N2p',h0,... % properties for (de)excitation species
                         0,0,0,...% properties for N2 VPR
                         numSp(5),'e'); % properties for the collisional species

   Sor_N2pelc=Sor_N2p_N2+Sor_N2p_N+Sor_N2p_e;



    c = 2.99792458e10; % cm/s
    h = 6.62607e-34;   % J/HZ
    WejN2p   =  E_elc_N2p(:,9)*c*h;
    Ev_N2p=(1./(exp(WejN2p/kb/Tv)-1)).*WejN2p;

%     Ev_N2p=zeros(size(E_elc_N2p,1),1);
%     cmntoJ=1.986e-23; % 1 cm-1
%     for i=1:size(E_elc_N2p,1)
%         vmax=E_elc_N2p(i,7);
%         Y=[E_elc_N2p(i,9); E_elc_N2p(i,10); E_elc_N2p(i,11); E_elc_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2p=exp(-Ev./kb/Tv);
%         Qvib_total=sum(exp(-Ev./kb/Tv));
%         Ev_N2p(i)=sum(Ev.*Qvib_N2p/Qvib_total);
%     end

   WAe_N2p_EE=0;
   WAe_N2p_EE=sum(Sor_N2p_e.*(E_elc_N2p(:,1)+Ev_N2p));

end

