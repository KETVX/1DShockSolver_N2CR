% In the dissociation source term calculaitons, all the rates under heavy particle excitation 
% should be given in advanced, since no annalytical expression is found.
function [Sor_N2p_Di, Sor_N_Di, Sor_Np_Di, WAe_N2p_Di] = Di_N2p(Ttr,Tv,Te, ...
                            E_elc_N2p,par_elc_N2p,num_N2pelc, ...% reactants
                            E_elc_N,par_elc_N,num_Nelc,...     % products
                            E_elc_Np,par_elc_Np,num_Npelc,...  % products
                            numSp,h0Sp)    
    c=3e10; % cm/s    
    h=6.62607015e-34;
    kb= 1.380649e-23;
    
    E_pro=zeros(length(E_elc_N),2);
    E_pro(:,1)=E_elc_N(:,1);
    E_pro(1:size(E_elc_Np,1),2)=E_elc_Np(:,1);

    par_pro=zeros(length(E_elc_N),2);
    par_pro(:,1)=par_elc_N(:,1);
    par_pro(1:size(par_elc_Np,1),2)=par_elc_Np(:,1);

    num_pro=zeros(length(E_elc_N),2);
    num_pro(:,1)=num_Nelc(:,1);
    num_pro(1:size(num_Npelc,1),2)=num_Npelc(:,1);
    
    h0_pro=[h0Sp(2),h0Sp(4)];
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% N2p + N2 → N + N+ + N2 %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2p_N2=[
            % 2008 Park cm3/s  
            1   3.01e-14*1e-6   0.5   101145   1   1   1;
            2   3.01e-13*1e-6   0.5   87955    1   1   1;
            3   9.94e-14*1e-6   0.5   64512    1   1   1;
            4   9.94e-14*1e-6   0.5   26814    1   1   1;

            5   0               0     0        2   1   1;
            ];

    [Scorce_N2p_N2, Source_N_N2,Source_Np_N2]=Source_Di(Ttr,Tv,Te,Ttr,N2p_N2, ...
                             E_elc_N2p,par_elc_N2p,num_N2pelc,h0Sp(3),...% reactants 
                             E_pro,par_pro,num_pro,h0_pro,...% products 
                             numSp(1),'N2p','N2'); % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% N2p + N → N + N+ + N %%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
    N2p_N=[
            % 2008 Park cm3/s                      %N elc state   %Np elc state
            1   3.01e-14*1e-6   0.5   101145   1   1   1; % No rates are found
            2   3.01e-13*1e-6   0.5   87955    1   1   1; % collision
            3   9.94e-14*1e-6   0.5   64512    1   1   1; % collision
            4   9.94e-14*1e-6   0.5   26814    1   1   1; % collision

            5   0               0     0        2   1   1;
            ];

    [Scorce_N2p_N, Source_N_N,Source_Np_N]=Source_Di(Ttr,Tv,Te,Ttr,N2p_N, ...
                             E_elc_N2p,par_elc_N2p,num_N2pelc,h0Sp(3),...% reactants 
                             E_pro,par_pro,num_pro,h0_pro,...% products 
                             numSp(2),'N2p','N'); % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% N2p + e → N + N+ + e %%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N2p_e=[
            % 2008 Park cm3/s
            1   3.88e-9*1e-6   0.408   101519  1   1   1;
            2   5.03e-9*1e-6   0.434   88244   1   1   1;
            3   1.69e-8*1e-6   0.498   64608   1   1   1;
            4   1.41e-8*1e-6   0.713   26438   1   1   1;

            % 1999 Teulet cm3/s
%             1   8.02e-31*1e-6   5.54   101117.1  1   1   2;
%             2   8.27e-26*1e-6   4.38   88142.4   1   1   2;
%             3   2.58e-32*1e-6   5.81   64328.3   1   1   2;
%             4   1.114e-11      -0.5     26438   1   1   2;
            5   1.31e-28*1e-6   4.93   35906.8   2   1   2;

            ];

    [Source_N2p_e, Source_N_e,Source_Np_e]=Source_Di(Ttr,Tv,Te,Te,N2p_e, ...
                             E_elc_N2p,par_elc_N2p,num_N2pelc,h0Sp(3),...% reactants 
                             E_pro,par_pro,num_pro,h0_pro,...% products 
                             numSp(5),'N2p','e'); % collision

    Sor_N2p_Di = Scorce_N2p_N2 + Scorce_N2p_N + Source_N2p_e;
    Sor_N_Di   = Source_N_N2   + Source_N_N   + Source_N_e;
    Sor_Np_Di  = Source_Np_N2  + Source_Np_N  + Source_Np_e;
    Sor_Np_Di  = Sor_Np_Di(1:size(E_elc_Np,1));


    % Boltzmann assumption for other vibrational states
%     WejN2p   =E_elc_N2p(:,9)*c*h;
%     ev_N2pEXC_avg= (1/2+1./exp(WejN2p/kb/Te-1)).*WejN2p; %average vib energy per particle J/particle
%     WAe_N2p_Di=-sum( Scorce_N2p_e.*(E_elc_N2p(:,5)-kb*Ttr-ev_N2pEXC_avg) );

    Source_Np_e_real=Source_Np_e(1:size(E_elc_Np,1));
%     WAe_N2p_Di=-( sum(Source_N_e.*E_elc_N(:,1)) + sum(Source_Np_e_real.*E_elc_Np(:,1)) -...
%                  sum(Source_N2p_e.*(E_elc_N2p(:,1))) );

    c = 2.99792458e10; % cm/s    
    h = 6.62607e-34;  % J/HZ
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

    WAe_N2p_Di=sum(Source_N_e.*E_elc_N(:,1)) + sum(Source_Np_e_real.*E_elc_Np(:,1)) +...
             sum(Source_N2p_e.*(E_elc_N2p(:,1)+Ev_N2p));
end


