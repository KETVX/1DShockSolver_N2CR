function [Sor_N2vib_Ion, Sor_N2_Ion, Sor_N2p_Ion, Sor_e_Ion, WAe_N2_Ion]=Ion_N2(Ttr,Tv,Te, ...
                           E_vib_N2,par_vib_N2,num_N2vib,...% reactants
                           E_elc_N2,par_elc_N2,num_N2elc,...
                           E_elc_N2p,par_elc_N2p,num_N2pelc, ...% products
                           par_e,numSp,h0Sp,massSp,U)        

    c=3e10; % cm/s    
    h=6.62607015e-34;
    kb= 1.380649e-23;
    E_pro=zeros(size(E_elc_N2p,1),2);
    E_pro(:,1)=E_elc_N2p(:,1);
%     elc_pro(1,2)=-6.197e3;

    par_pro=zeros(size(E_elc_N2p,1),2);
    par_pro(:,1)=par_elc_N2p(:,1);
    par_pro(1,2)=par_e;

    num_pro=zeros(size(E_elc_N2p,1),2);
    num_pro(:,1)=num_N2pelc(:,1);
    num_pro(1,2)=numSp(5);

    h0_pro=[h0Sp(3),h0Sp(5)];
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% N2 + N2 → N2p + e + N2  %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    Source_N2vib_N2=0; Source_N2elc_N2=0; Source_N2p_N2=0; Source_e_N2=0;

    N2_N2=[
            %2014 Annaloro POP m3/s
            1   1   1.593e-25   1.139   173451   2
            ];

    [Source_N2vib_N2,Source_N2elc_N2,Source_N2p_N2,Source_e_N2]=Source_Ion(Ttr,Tv,Te,Ttr,N2_N2, ...
                             E_vib_N2,par_vib_N2,num_N2vib, ... % reactants 
                             E_elc_N2,par_elc_N2,num_N2elc,h0Sp(1),...
                             E_pro,par_pro,num_pro,h0_pro,...% products 
                             numSp(1),'N2','N2'); % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2 + N → N2p + e + N  %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source_N2vib_N=0; Source_N2elc_N=0; Source_N2p_N=0; Source_e_N=0;
    % not considered in Annaloro's thesis
%     N2_N=[
%            0 ];
% 
%     [Source_N2vib_N,Source_N2elc_N,Source_N2p_N,Source_e_N]=Source_Ion(Ttr,Te,Ttr,N2_N, ...
%                              E_vib_N2,par_vib_N2,num_N2vib, ... % reactants 
%                              E_elc_N2,par_elc_N2,num_N2elc,h0Sp(1),...
%                              E_pro,par_pro,num_pro,h0_pro,...% products 
%                              numSp(2),'N2','N'); % collision

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N2 + e → N2p + e + e %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source_N2vib_e=0;Source_N2elc_e=0;Source_N2p_e=0;Source_e_e=0;
    N2_e=[
            % Capitelli m3/s
            1  1   2.750e-19       1.500   178027    2;  % N2(X) → N2p(X) + e
            1  2   2.953e-18       0.714   193623    2;  % N2p(A) + e
            1  3   3.817e-19       0.822   216810    2;  % N2p(B) + e
%             1  4   1.888e-18       0.603   255026    2;  % N2p(D) + e
            1  5   2.200e-18       0.599   273610    2;  % N2p(C) + e

            % 1999 Teulet  cm3/s
            %N2 %N2p
%             1  1  8.58e-12*1e-6       0.72   184300.2    2;  % N2(X) → N2p(X) + e
%             1  2  1.54e-13*1e-6       1.11   187758.5    2;  % N2p(A) + e
%             1  3  1.80e-12*1e-6       0.81   217667.8    2;  % N2p(B) + e
%             1  5  1.51e-13*1e-6       0.94   262404.0    2;  % N2p(C) + e

            2  1    5.48e-16*1e-6       1.43   93478.3     2;  % N2(A) → N2p(X) + e
            2  2    5.45e-15*1e-6       1.25   111483.2    2;
            2  3    6.03e-18*1e-6       1.77   122005.4    2;  % this
%             rate makes N2p(B) number density negative at first steps
            2  5    1.11e-12*1e-6       0.63   203145.8    2;  % N2p(C) + e

            3  1    1.60e-13*1e-6       1.00   87863.1     2;  % N2(B) → N2p(X) + e
            3  2    1.01e-11*1e-6       0.62   107537.3    2;
            3  3    1.27e-15*1e-6       1.36   113666.1    2;
            3  5    1.45e-11*1e-6       0.42   189136.4    2;  % N2p(C) + e

            10  1   2.43e-15*1e-6       1.52   52847.1     2;  % N2(C) → N2p(X) + e
            10  2   7.00e-15*1e-6       1.40   64344.5     2;
            10  3   2.30e-18*1e-6       2.09   82522.5     2;
            10  5   7.90e-18*1e-6       1.84   142103.0    2;  % N2p(C) + e

            ]; 

    [Source_N2vib_e,Source_N2elc_e,Source_N2p_e,Source_e_e]=Source_Ion(Ttr,Tv,Te,Te,N2_e, ...
                             E_vib_N2,par_vib_N2,num_N2vib, ... % reactants 
                             E_elc_N2,par_elc_N2,num_N2elc,h0Sp(1),...
                             E_pro,par_pro,num_pro,h0_pro,...% products 
                             numSp(5),'N2','e'); % collision
    
    Sor_N2vib_Ion= Source_N2vib_N2 +Source_N2vib_N +Source_N2vib_e;
    Sor_N2_Ion   = Source_N2elc_N2 +Source_N2elc_N +Source_N2elc_e;
    Sor_N2p_Ion  = Source_N2p_N2   +Source_N2p_N   +Source_N2p_e;
    Sor_e_Ion    = Source_e_N2     +Source_e_N     +Source_e_e;


    E_electron= 3/2*kb*Te + kb*Te + massSp(5)*U*U/2; % J/particle

    c = 2.99792458e10; % cm/s    
    h = 6.62607e-34;  % J/HZ
    WejN2   =  E_elc_N2(:,9)*c*h;
    Ev_N2EXC   =(1./(exp(WejN2/kb/Tv)-1)).*WejN2;
    
    WejN2p  =  E_elc_N2p(:,9)*c*h;
    Ev_N2p=(1./(exp(WejN2p/kb/Tv)-1)).*WejN2p;

%     Ev_N2EXC=zeros(size(E_elc_N2,1),1); Ev_N2p=zeros(size(E_elc_N2p,1),1);
%     for i=1:size(E_elc_N2,1)
%         vmax=E_elc_N2(i,7);
%         Y=[E_elc_N2(i,9); E_elc_N2(i,10); E_elc_N2(i,11); E_elc_N2(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2=exp(-Ev./kb/Tv);
%         Qvib_total=sum(exp(-Ev./kb/Tv));
%         Ev_N2EXC(i)=sum(Ev.*Qvib_N2/Qvib_total);
%     end
% 
%     for i=1:size(E_elc_N2p,1)
%         vmax=E_elc_N2p(i,7);
%         Y=[E_elc_N2p(i,9); E_elc_N2p(i,10); E_elc_N2p(i,11); E_elc_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Ev=(Ev-Ev(1));
%         Qvib_N2p=exp(-Ev./kb/Tv);
%         Qvib_total=sum(exp(-Ev./kb/Tv));
%         Ev_N2p(i)=sum(Ev.*Qvib_N2p/Qvib_total);
%     end

    WAe_N2_N2=-sum(Source_N2p_N2)*E_electron;
    WAe_N2_N =-sum(Source_N2p_N)*E_electron;
    WAe_N2_e =sum(Source_N2vib_e.*(E_vib_N2(:,1))) +...
              sum(Source_N2elc_e.*(E_elc_N2(:,1)+Ev_N2EXC)) +...
              sum(Source_N2p_e.*(E_elc_N2p(:,1)+Ev_N2p))  - ...
              Source_e_e*(kb*Te + massSp(5)*U*U/2) ;
%     WAe_N2_e=sum(Source_N2vib_e.*E_N2X) + sum(Source_N2elc_e.*E_N2EXC) +...
%          sum(Source_N2p_e.*E_N2p)   - sum(Source_N2p_e)*E_electron;

    WAe_N2_Ion= WAe_N2_N2 + WAe_N2_N + WAe_N2_e;

end

