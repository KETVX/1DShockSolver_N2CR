% In the dissociation source term calculaitons, all the rates under heavy particle excitation 
% should be given in advanced, since no annalytical expression is found.

function [Sor_N2_Di, Sor_N_Di, WAe_N2_Di, Sor_N2_Di_source] = Di_N2_source(Ttr,Tv,Te, ...
                        E_elc_N2,par_elc_N2,Num_N2elc, ...% reactants
                        E_elc_N,par_elc_N,Num_Nelc,NumSp,h0Sp,i)      % products

    c=3e10; % cm/s    
    h=6.62607015e-34;
    kb= 1.380649e-23;
    E_pro=[E_elc_N(:,1),E_elc_N(:,1)];
    par_pro=[par_elc_N,par_elc_N];
    Num_pro=[Num_Nelc,Num_Nelc];
    h0_pro=[h0Sp(2),h0Sp(2)];
    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2 + N2 → N + N + N2 %%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    N2_N2=[
            1   0               0     0       1              1              1;  % already calculated in DVTVVVe_N2

            % 2008 Park cm3/s
            %reactant energy level            %N elc state   %N elc state   %reaction type
            2   1.05e-8*1e-6   -1.6   41057   1              1              1;  % N(4S)+N(4S)
            3   1.05e-8*1e-6   -1.6   55175   1              2              1;  % N(4S)+N(2D)
            4   1.05e-8*1e-6   -1.6   54903   1              2              1;  % N(4S)+N(2D)
            5   1.05e-8*1e-6   -1.6   45602   1              3              1;  % N(4S)+N(2P) 

%             2024 Aiken m3/s
%             2   1.092e-7   -1.6     41057                                     1     1     2;  % N(4S)+N(4S)
%             3   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(3,1))/kb  1     2     2;  % N(4S)+N(2D)
%             4   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(4,1))/kb  1     2     2;  % N(4S)+N(2D)
%             5   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(3,2)-E_elc_N2(5,1))/kb  1     3     2;  % N(4S)+N(2P)
            6   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(6,1))/kb   2     2     2;   % N(4S)+N(2D) 
            7   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(7,1))/kb   2     2     2;   % N(4S)+N(2D) 
            8   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(8,1))/kb   2     2     2;   % N(4S)+N(2D) 
            9   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(9,1))/kb   1     2     2;   % N(4S)+N(2D) 
            10  1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(10,1))/kb  1     2     2;   % N(4S)+N(2D) 
            11  1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(11,1))/kb  1     2     2;   % N(4S)+N(2D) 
            ];
            [Scorce_N2_N2, Source_N_N21,Source_N_N22]=Source_Di(Ttr,Tv,Te,Ttr,N2_N2, ...
                             E_elc_N2, par_elc_N2, Num_N2elc, h0Sp(1),...% reactants 
                             E_pro,    par_pro,    Num_pro,   h0_pro,...% products 
                             NumSp(1),'N2','N2'); % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2 + N → N + N+ N %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 

    N2_N=[
            1   0               0     0       1  1  1;  % already calculated in DVTVVVe_N2

            % 2008 Park cm3/s                 %N elc state   %N elc state
            2   4.49e-8*1e-6   -1.6   41057   1  1  1;  % N(4S)+N(4S)
            3   4.49e-8*1e-6   -1.6   55175   1  2  1;  % N(4S)+N(2D)
            4   4.49e-8*1e-6   -1.6   54903   1  2  1;  % N(4S)+N(2D)
            5   4.49e-8*1e-6   -1.6   45602   1  3  1;  % N(4S)+N(2D)

%             5   4.49e-8*1e-6   -1.6   45602   1  3  1;  % N(4S)+N(2D)
            
%             % 2024 Aiken m3/s
%             2   1.092e-7   -1.6     41057                                     1     1     2;  % N(4S)+N(4S)
%             3   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(3,1))/kb  1     2     2;  % N(4S)+N(2D)
%             4   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(4,1))/kb  1     2     2;  % N(4S)+N(2D)
%             5   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(3,2)-E_elc_N2(5,1))/kb  1     3     2;  % N(4S)+N(2P)
            6   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(6,1))/kb   2     2     2;   % N(4S)+N(2D) 
            7   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(7,1))/kb   2     2     2;   % N(4S)+N(2D) 
            8   1.092e-7   -1.9420  (E_pro(2,1)+E_pro(2,2)-E_elc_N2(8,1))/kb   2     2     2;   % N(4S)+N(2D) 
            9   1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(9,1))/kb   1     2     2;   % N(4S)+N(2D) 
            10  1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(10,1))/kb  1     2     2;   % N(4S)+N(2D) 
            11  1.092e-7   -1.9420  (E_pro(1,1)+E_pro(2,2)-E_elc_N2(11,1))/kb  1     2     2;   % N(4S)+N(2D) 
            ];
    [Scorce_N2_N, Source_N_N1,Source_N_N2]=Source_Di(Ttr,Tv,Te,Ttr,N2_N, ...
                             E_elc_N2,par_elc_N2,Num_N2elc,h0Sp(1),...% reactants 
                             E_pro,   par_pro,   Num_pro,  h0_pro,...% products 
                             NumSp(2),'N2','N');  % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2 + e → N + N + e %%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source_N2_e=0; Source_N_e1=0; Source_N_e2=0;
    if i>1
        N2_e=[
                % 2008 Park cm3/s                  %N elc state   %N elc state
                1   0              0       0       1  1  1; % already calculated in DVTVVVe_N2
    %             2   1.43e-8*1e-6   0.605   40877   1  1  1;
    %             3   1.03e-7*1e-6   0.533   55172   1  2  1;
                4   1.04e-7*1e-6   0.534   54897   1  2  1;
                5   0              0.811   17490   1  3  1; % N(4S)+N(2P)
    %             5   4.00e-7*1e-6   0.811   17490   1  3  1; % N(4S)+N(2P) This rate brings divergence at first steps
    
                % 1999 Teulet cm3/s 
                2   6.61e-20*1e-6  2.980   41669.6   1  1  2; 
                3   4.50e-23*1e-6  3.730   55586.8   1  2  2; 
                10  5.14e-21*1e-6  3.270   12892.7   1  2  2; 
    
                6   0              2.980   41669.6   2  2  2; 
                7   0              3.730   55586.8   2  2  2; 
                8   0              3.270   12892.7   2  2  2; 
                9   0              3.270   12892.7   1  2  2; 
                11  0              3.270   12892.7   1  2  2;
                ]; 
    else
                N2_e=[
                % 2008 Park cm3/s                  %N elc state   %N elc state
                1   0              0       0       1  1  1; % already calculated in DVTVVVe_N2
    %             2   1.43e-8*1e-6   0.605   40877   1  1  1;
    %             3   1.03e-7*1e-6   0.533   55172   1  2  1;
                4   1.04e-7*1e-6   0.534   54897   1  2  1;
%                 5   0              0.811   17490   1  3  1; % N(4S)+N(2P)
                5   4.00e-7*1e-6   0.811   17490   1  3  1; % N(4S)+N(2P) This rate brings divergence at first steps
    
                % 1999 Teulet cm3/s 
                2   6.61e-20*1e-6  2.980   41669.6   1  1  2; 
                3   4.50e-23*1e-6  3.730   55586.8   1  2  2; 
                10  5.14e-21*1e-6  3.270   12892.7   1  2  2; 
    
                6   0              2.980   41669.6   2  2  2; 
                7   0              3.730   55586.8   2  2  2; 
                8   0              3.270   12892.7   2  2  2; 
                9   0              3.270   12892.7   1  2  2; 
                11  0              3.270   12892.7   1  2  2;
                ]; 
    end

    % The forward dissociation rate is controled by Te accroding to park's
    % paper "Rate Parameters for Electonic Excitation of Diatomic Molecules 1. Electon-Impact Processes"
    [Source_N2_e, Source_N_e1,Source_N_e2]=Source_Di(Ttr,Tv,Te,Te,N2_e, ...
                             E_elc_N2,par_elc_N2,Num_N2elc,h0Sp(1),...% reactants 
                             E_pro,   par_pro,   Num_pro,  h0_pro,...% products 
                             NumSp(5),'N2','e');  % collision

    Sor_N2_Di=Scorce_N2_N2+Scorce_N2_N+Source_N2_e;
    Sor_N2_Di_source=repmat(Scorce_N2_N2,[1,3]);
    Sor_N2_Di_source(:,2)=Scorce_N2_N;
    Sor_N2_Di_source(:,3)=Source_N2_e;

    Sor_N_Di=Source_N_N21+Source_N_N22+Source_N_N1+Source_N_N2+Source_N_e1+Source_N_e2;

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

%     WAe_N2_Di=-( sum(Source_N_e1.*E_elc_N(:,1)) + sum(Source_N_e2.*E_elc_N(:,1)) -...
%                  sum(Source_N2_e.*(E_elc_N2(:,1))) );
    WAe_N2_Di=sum(Source_N_e1.*E_elc_N(:,1)) + sum(Source_N_e2.*E_elc_N(:,1)) +...
              sum(Source_N2_e.*(E_elc_N2(:,1)+Ev_N2EXC));
end


