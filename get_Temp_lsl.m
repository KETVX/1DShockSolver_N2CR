function [Tv_N2X, T_elc, T_N2exclev, T_N2pexclev]=get_Temp_lsl(Ttr,T_elc,Te, ...
                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
                    Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc)

    NA=6.02214076e23; 
    eVtoJ=1.60217662e-19; % 1 eV
    kb= 1.380649e-23; % J/K
    h = 6.62607e-34;  % J/HZ
    c = 2.99792458e10; % cm/s
    vib_lad_N2(:,1)=vib_lad_N2(:,1)./NA; % convert J/mol to J/particle
    elc_lad_N2(:,1)=elc_lad_N2(:,1)./NA; 
    elc_lad_N2(:,5)=elc_lad_N2(:,5)./NA; 
    elc_lad_N(:,1)=elc_lad_N(:,1)./NA; 
    elc_lad_N2p(:,1)=elc_lad_N2p(:,1)./NA; 
    elc_lad_N2p(:,5)=elc_lad_N2p(:,5)./NA; 
    elc_lad_Np(:,1)=elc_lad_Np(:,1)./NA; 

    myColors = ["#0780cf"; "#f06464"; "#f7af59"; "#9489fa"; "#f0da49"; "#009db2"; 
            "#71c16f"; "#2aaaef"; "#5690dd"; "#bd88f5"; "#024b51"; "#765005"];
    A1=myColors(1);
    A2=myColors(2);
    A3=myColors(3);
    A4=myColors(4);

    %-------------------------- N2X_vib --------------------------%
%     y=log(Mol_N2vib.*NA./vib_lad_N2(:,2));
%     x=vib_lad_N2(:,1)./eVtoJ;
%     p = polyfit(x, y, 1);
%     Tv_N2X=-1/p(1)/kb*eVtoJ;
%     a=p(1); b=p(2);%b=y(1)-a*vib_lad_N2(1,1)./eVtoJ;y(1)-a*vib_lad_N2(1,1)./eVtoJ;
%     y=@(x) a*x+b; 
%     energy=(0:55);
%     plot(x, exp(y(x)),'-','LineWidth',1.5,'color',myColors(1));hold on;
%     plot(x, Mol_N2vib.*NA./vib_lad_N2(:,2) ,'o','LineWidth',1.5,'color',myColors(1));hold on;
%     set(gca, 'YScale', 'log');

    y=log(Mol_N2vib.*NA./vib_lad_N2(:,2));
    x=vib_lad_N2(:,1)./eVtoJ;
    % only fit with the slope
    poly_func=@(a) a*(x-x(1))+y(1)-y; 
    % fit with the full linear function
%     poly_func=@(a) a*(x)-y+log(sum(Mol_N2vib).*NA/sum(exp(-(vib_lad_N2(:,1)-vib_lad_N2(1,1))./kb/(-1/a/kb*eVtoJ)))); 
    A0=-1;
    opt = optimoptions(@lsqnonlin,'Algorithm','trust-region-reflective',...
    'OptimalityTolerance',1e-3,'MaxFunctionEvaluations',100,'Display','off');
    Apara=lsqnonlin(poly_func,A0,[],[],opt);

    Tv_N2X=-1/Apara/kb*eVtoJ;
%     fun =@(x) Apara*(x-x(1))+y(1); 
%     fun =@(x) Apara*(x)+log(sum(Mol_N2vib).*NA/sum(exp(-(vib_lad_N2(:,1)-vib_lad_N2(1,1))./kb/(-1/Apara/kb*eVtoJ)))); 
%     plot(x, exp(fun(x)),'-','LineWidth',1.5,'color',myColors(1));hold on;
%     plot(x, Mol_N2vib.*NA./vib_lad_N2(:,2) ,'o','LineWidth',1.5,'color',myColors(1));hold on;
%     set(gca, 'YScale', 'log');

    %-------------------------- N2_exc --------------------------%
    [T_elc(1), y]=calc_Telc(Ttr,Tv_N2X,T_elc(1),Te,vib_lad_N2,elc_lad_N2,Mol_N2elc.*NA);

%     plot(elc_lad_N2(:,1)./eVtoJ,exp(y),'-','LineWidth',1.5,'color',myColors(1));hold on;
%     plot(elc_lad_N2(:,1)./eVtoJ,Mol_N2elc.*NA./elc_lad_N2(:,2) ,'o','LineWidth',1.5,'color',myColors(1));hold on;
%     set(gca, 'YScale', 'log');

    Be=elc_lad_N2(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
    Qvib=zeros(size(elc_lad_N2,1),1);
    for i=1:size(elc_lad_N2,1)
        vmax=elc_lad_N2(i,7);
        Y=[elc_lad_N2(i,9); elc_lad_N2(i,10); elc_lad_N2(i,11); elc_lad_N2(i,12)];
        Ev=cal_Ev(Y,vmax);
        Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/T_elc(1)));
    end
    Qvib(1)=sum(exp(-(vib_lad_N2(:,1))./kb/Tv_N2X));
    Qvibronic=elc_lad_N2(:,2).*Qvib.*Qrot;
    T_N2exclev=-(elc_lad_N2(1,1)-elc_lad_N2(:,1))./(kb*log(Qvibronic./Qvibronic(1)*Mol_N2elc(1)./Mol_N2elc));
    T_N2exclev(1)=0;


    %-------------------------- N_exc --------------------------%
    y=log(Mol_Nelc.*NA./elc_lad_N(:,2));
    x=elc_lad_N(:,1)./eVtoJ;
%     p = polyfit(x, y, 1);
%     T_elc(2)=-1/p(1)/kb*eVtoJ;
    poly_func=@(a) a*(x-x(1))+y(1)-y; 
    A0=-1;
    opt = optimoptions(@lsqnonlin,'Algorithm','trust-region-reflective',...
    'OptimalityTolerance',1e-3,'MaxFunctionEvaluations',100,'Display','off');
    Apara=lsqnonlin(poly_func,A0,[],[],opt);
    T_elc(2)=-1/Apara/kb*eVtoJ;


%     a=p(1); b=y(1)-a*elc_lad_N(1,1)./eVtoJ;
%     y=@(x) a*x+b; 
%     energy=(0:20);
%     plot(energy,exp(y(energy)),'o-','LineWidth',1.5,'color',myColors(2));hold on;
%     plot(elc_lad_N(:,1)./eVtoJ ,Mol_Nelc.*NA./elc_lad_N(:,2) ,'o-','LineWidth',1.5,'color',myColors(2));hold on;
%     set(gca, 'YScale', 'log');

    %-------------------------- N2p_exc --------------------------%
    [T_elc(3), y]=calc_Telc(Ttr,Tv_N2X,T_elc(3),Te,0,elc_lad_N2p,Mol_N2pelc.*NA);
%     plot(elc_lad_N2p(:,1)./eVtoJ,exp(y),'-','LineWidth',1.5,'color',myColors(1));hold on;
%     plot(elc_lad_N2p(:,1)./eVtoJ,Mol_N2pelc.*NA./elc_lad_N2p(:,2) ,'o','LineWidth',1.5,'color',myColors(1));hold on;
%     set(gca, 'YScale', 'log');

    Be=elc_lad_N2p(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
    Qvib=zeros(size(elc_lad_N2p,1),1);
    for i=1:size(elc_lad_N2p,1)
        vmax=elc_lad_N2p(i,7);
        Y=[elc_lad_N2p(i,9); elc_lad_N2p(i,10); elc_lad_N2p(i,11); elc_lad_N2p(i,12)];
        Ev=cal_Ev(Y,vmax);
        Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/T_elc(3)));
    end
    Qvibronic=elc_lad_N2p(:,2).*Qvib.*Qrot;
    T_N2pexclev=-(elc_lad_N2p(1,1)-elc_lad_N2p(:,1))./(kb*log(Qvibronic./Qvibronic(1)*Mol_N2pelc(1)./Mol_N2pelc));
    T_N2pexclev(1)=0;

    %-------------------------- Np_exc --------------------------%
    y=log(Mol_Npelc.*NA./elc_lad_Np(:,2));
    x=elc_lad_Np(:,1)./eVtoJ;
%     p = polyfit(x, y, 1);
%     T_elc(4)=-1/p(1)/kb*eVtoJ;

    poly_func=@(a) a*(x-x(1))+y(1)-y; 
    A0=-1;
    opt = optimoptions(@lsqnonlin,'Algorithm','trust-region-reflective',...
    'OptimalityTolerance',1e-3,'MaxFunctionEvaluations',100,'Display','off');
    Apara=lsqnonlin(poly_func,A0,[],[],opt);
    T_elc(4)=-1/Apara/kb*eVtoJ;

%     a=p(1); b=y(1)-a*elc_lad_Np(1,1)./eVtoJ;
%     y=@(x) a*x+b; 
%     energy=(0:20);
%     plot(energy,exp(y(energy)),'o-','LineWidth',1.5,'color',myColors(4));hold on;
%     plot(elc_lad_Np(:,1)./eVtoJ ,Mol_Npelc.*NA./elc_lad_Np(:,2) ,'o-','LineWidth',1.5,'color',myColors(4));hold on;
%     set(gca, 'YScale', 'log');



    close all;
end


