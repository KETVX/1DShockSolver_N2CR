function [Sor_N2vib,Sor_N2elc,WAe_N2_EE]=EE_N2_source(Ttr,Tv,Te, ...
        E_vib_N2,E_elc_N2,Num_N2elc,Num_N2vib,NumSp,massSp,h0,...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
%     eVtoJ=1.60217662e-19; % 1 eV
%     kb_eV=kb/eVtoJ;
    NA=6.02214076e23;

%     Sor_N2vib=zeros(length(vib_lad_N2),1);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% N2 + N2 → N2 + N2 %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2_N2=[
        
           %2008 Park (Arrhenius K=A*(T/6000)^n*exp(-B/T)) cm3/s
           1  2  1.29e-15*1e-6  0.507  72737    1; 
%            2  3  1.64e-8*1e-6  -0.777  28892    1;
           3  4  2.92e-7*1e-6  -2.309  34602    1;
           4  5  3.69e-11*1e-6  0.5    9291     1;
           
           %2017 Curden (300 K No temperature dependence) cm3/s
           3  2  1.5e-11*1e-6   0      0        3;
           
           %2010 Starik (Arrhenius K=A*T^n*exp(-B/T))    cm3/s 
%            3  2  3e13*1e-6       0      0        2;          

            % 2001 Capitelli (298 K No temperature dependence)
%                    2  1  3e-16*1e-6     0       0        3;                  
           3  1  2e-12*1e-6     0       0        3;                 
%                    10 6  1e-11*1e-6     0       0        3;
%                    6  3  1.9e-13*1e-6   0       0        3;

            % 1992 Kossyi (298 K No temperature dependence)
%                    3  2  5e-11*1e-6     0       0        3;                  
%             10  3  3.305e-11*1e-6     0       0        3;                  

            % 2001 Starikovskaia cm3/mol/s         
            3  10  1.99e13*1e-6/NA     0       42700        2;     

%             % 2010 Foissac (298 K No temperature dependence)
%                   10  6  10e-11    0       0        0;

    % 2014 Annaloro PoP (Arrhenius K=A*T^n*exp(-B/T)) m3/s 
           1  4  9.006e-26  0.935  83145    2; 
           1  5  7.655e-26  0.926  92284    2;
           1  6  7.241e-26  0.924  94934    2;
           1  7  6.973e-26  0.924  96632    2;
           1  8  6.363e-26  0.923  100479   2;
           1  9  3.252e-26  0.941  121802   2;
           1  10 2.937e-26  0.946  124393   2;
           1  11 1.963e-26  0.966  133655   2
           ];

    [Sor_N2_N2, Sor_N2vib1]=Source_exc_source(N2_N2,Ttr,Te,Ttr, ...
                         E_elc_N2,par_elc_N2,Num_N2elc,'N2',h0,... % properties for (de)excitation species
                         E_vib_N2,par_vib_N2,Num_N2vib,...% properties for N2 VPR
                         NumSp(1),'N2'); % properties for the collisional species

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% N2 + N → N + N2 %%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2_N=[
            % 2008 Park (Arrhenius K=A*(T/6000)^n*exp(-B/T)) cm3/s
            1  2  4.34e-10*1e-6  0.507  72737   1;  
            2  3  5.10e-9*1e-6  -0.016  19253   1;
            3  4  6.06e-9*1e-6   0.051  5892    1;
            4  5  3.69e-10*1e-6  0.5    9291    1;

            % 2001 Capitelli (298 K No temperature dependence)
%             2  1  2e-12*1e-6     0       0        3;


            % 1992 Kossyi (298 K No temperature dependence)
%             3  2  1e-10*1e-6     0       0        3;   
%             6  3  3.304e-11*1e-6     0       0        3;   

            % 1958 Flagan (K=A*T^n) cm3/s 
%             2  1  5.1e-3*1e-6        -2.23   0      4;
            
            % 2010 Starik (Arrhenius K=A*T^n*exp(-B/T))  cm3/s 
%             3  2  6.02e-12*1e-6        0      0       2;
            3  10  1.99e-13*1e-6        0      12285   2];

   [Sor_N2_N, Sor_N2vib2]=Source_exc_source(N2_N,Ttr,Te,Ttr, ...
                     E_elc_N2,par_elc_N2,Num_N2elc,'N2',h0,... % properties for (de)excitation species
                     E_vib_N2,par_vib_N2,Num_N2vib,...% properties for N2 VPR
                     NumSp(2),'N'); % properties for the collisional species


    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% N2 + e → e + N2 %%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2_e=0; Sor_N2vib3=0;
    N2_e=[

    % 2014 Annaloro PoP (Arrhenius K=A*T^n*exp(-B/T)) m3/s 
          1  2  2.233e-18      0.717  71493   2;       
          1  3  3.977e-16      0.280  85958   2;
          1  4  1.063e-18      0.843  85327   2;
          1  5  1.430e-17      0.492  95079   2;  
          1  6  6.802e-19      0.788  98471   2;
          1  7  2.305e-17      0.529  99272   2;
          1  8  9.319e-17      0.330  103923  2;
          1  9  4.960e-14     -0.119  127901  2;
          1  10 4.413e-14     -0.111  129395  2;
          1  11 1.562e-20      0.907  137419  2;

    % 1999 Teulet (Arrhenius K=A*T^n*exp(-B/T)) cm3/s 
%            1  2  5.48e-11*1e-6      0.55  57700.3   2;       
%            1  3  1.89e-10*1e-6      0.50  75287.5   2;
%            1  6  8.86e-04*1e-6     -1.13  124965.8  2;
          2  3  6.47e-13*1e-6      1.25  9229      2;
%            2  6  2.85e-09*1e-6      0.28  46655     2;
          3  10  1.15e-03*1e-6     -0.99  44385.4   2];

   [Sor_N2_e, Sor_N2vib3]=Source_exc_source(N2_e,Ttr,Te,Te, ...
                     E_elc_N2,par_elc_N2,Num_N2elc,'N2',h0,... % properties for (de)excitation species
                     E_vib_N2,par_vib_N2,Num_N2vib,...% properties for N2 VPR
                     NumSp(5),'e'); % properties for the collisional species
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib=Sor_N2vib1+Sor_N2vib2+Sor_N2vib3;
    Sor_N2elc=repmat(Sor_N2_N2,[1,1,3]);
    Sor_N2elc(:,:,2)=Sor_N2_N;
    Sor_N2elc(:,:,3)=Sor_N2_e;

    c = 2.99792458e10; % cm/s    
    h = 6.62607e-34;  % J/HZ
    WejN2   =  E_elc_N2(:,9)*c*h;
    Ev_N2EXC=(1./exp(WejN2/kb/Te-1)).*WejN2;

    Ev_N2EXC=zeros(size(E_elc_N2,1),1); 
    cmntoJ=1.986e-23; % 1 cm-1
    for i=1:size(E_elc_N2,1)
        vmax=E_elc_N2(i,7);
        Y=[E_elc_N2(i,9); E_elc_N2(i,10); E_elc_N2(i,11); E_elc_N2(i,12) ];
        Ev=cal_Ev(Y,vmax);
        Ev=(Ev-Ev(1));
        Qvib_N2=exp(-Ev./kb/Te);
        Qvib_total=sum(exp(-Ev./kb/Te));
        Ev_N2EXC(i)=sum(Ev.*Qvib_N2/Qvib_total);
    end

    WAe_N2_EE=sum(Sor_N2vib3.*E_vib_N2(:,1)) + sum(Sor_N2_e.*(E_elc_N2(:,1)+Ev_N2EXC));
end


