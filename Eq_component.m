clear;
NA=6.02214076e23; kb= 1.380649e-23; % J/K
cmntoJ=1.986e-23; % 1 cm-1
eVtoJ=1.60217662e-19; % 1 eV

% N2 vibrational levels
vib_lad = importdata('Energy_ladders/N2＆O2＆NO_vib_ladders.dat');
vib_lad_N2= zeros(length(vib_lad),2);
vib_lad_N2(:,1)=vib_lad(:,2).*eVtoJ; % unit conversion to J/mol
vib_lad_N2(:,2)=1;
nlel_vib_N2=length(vib_lad_N2);

% N2 electronic levels
elc_lad_N2 = importdata('Energy_ladders/N2_elc_ladders.dat');
elc_lad_N2(:,1)=elc_lad_N2(:,1).*cmntoJ; % convert cm-1 to J/mol
elc_lad_N2(:,5)=elc_lad_N2(:,5).*cmntoJ; % convert cm-1 to J/mol
nlel_elc_N2=size(elc_lad_N2,1); 

% N electronic levels
elc_lad_N = importdata('Energy_ladders/N_elc_ladders.dat');
elc_lad_N(:,1)=elc_lad_N(:,1).*cmntoJ; % convert cm-1 to J/mol
nlel_elc_N=length(elc_lad_N);

% N2+ electronic levels
elc_lad_N2p = importdata('Energy_ladders/N2+_elc_ladders.dat');
elc_lad_N2p(:,1)=elc_lad_N2p(:,1).*cmntoJ; % convert cm-1 to J/mol
elc_lad_N2p(:,5)=elc_lad_N2p(:,5).*cmntoJ; % convert cm-1 to J/mol
nlel_elc_N2p=size(elc_lad_N2p,1);

% N+ electronic levels
elc_lad_Np= importdata('Energy_ladders/N+_elc_ladders.dat');
elc_lad_Np(:,1)=elc_lad_Np(:,1).*cmntoJ; % convert cm-1 to J/mol
nlel_elc_Np=length(elc_lad_Np);

Ttr=10000; Tv=10000; Te=9683.4;
%-------------------------------------------------------------------------%
    h = 6.62607e-34;  % J/HZ
    kb= 1.380649e-23; % J/K
    c = 2.99792458e10; % cm/s
    NA=6.02214076e23;
    sigma=[2 1 2 1 1];
    I = [1.400892E-39 0 1.449102E-39 0 0].*1e-7;  % moment of inertia kg*m^2
    masswSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg
    h0Sp=[0; 470818; 1509508; 1873149;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,

%-------------------------------------------------------------------------%   

    Qtrans=power(2*pi*masswSp.*kb*Ttr/h/h,1.5); 
%-------------------------------------------------------------------------%

    Qrot=8*pi*pi*I.*kb*Ttr/h/h./sigma;
%-------------------------------------------------------------------------%
    thetav_N2=elc_lad_N2(:,9)*c*h/kb;
    Qvib_N2=1./(1-exp(-thetav_N2./Te));

    thetav_N2p=elc_lad_N2p(:,9)*c*h/kb;
    Qvib_N2p=1./(1-exp(-thetav_N2p./Te));
%-------------------------------------------------------------------------%

% partition functions of individe states
%%{
    % N2 vibrational elc_degeneracy*vib_degeneracy**Qtrans*Qrot
    % only translational and rotational partition functions are needed to be 
    % considered sicne N2(X,v) is vibrationally specific
    par_vib_N2=elc_lad_N2(1,2)*1.0*Qrot(1)*Qtrans(1);

    % N2 electronic elc_degeneracy*Qvib*Qtrans*Qrot
    % only translational, rotational, and vibrational partition functions, 
    % and degeneracy of electronic states are needed to be considered sicne 
    % N2(X,v) is vibrationally specific
    par_elc_N2=elc_lad_N2(:,2).*Qvib_N2*Qrot(1).*Qtrans(1);

    % N electronic elc_degeneracy*Qtrans
    par_elc_N=elc_lad_N(:,2).*Qtrans(2);

    % N2p electronic elc_degeneracy*Qvib*Qrot*Qtrans
    par_elc_N2p=elc_lad_N2p(:,2).*Qvib_N2p*Qrot(3).*Qtrans(3);

    % Np electronic elc_degeneracy*Qtrans
    par_elc_Np=elc_lad_Np(:,2).*Qtrans(4);

    par_e=2*power(2*pi*masswSp(5)*kb*Te/h/h,1.5);

%}

    par_Sp(1)=sum(par_elc_N2);
    par_Sp(2)=sum(par_elc_N);
    par_Sp(3)=sum(par_elc_N2p);
    par_Sp(4)=sum(par_elc_Np);
    par_Sp(5)=par_e;

    E_vib_N2 =  [h0Sp(1) + vib_lad_N2(:,1), vib_lad_N2(:,2:size(vib_lad_N2,2))];

    WejN2    =  elc_lad_N2(:,9)*c*h;    %↓average vib energy per particle J/particle
    E_elc_N2 =  [h0Sp(1) + (1/2+1./exp(WejN2/kb/Te-1)).*WejN2 + elc_lad_N2(:,1), elc_lad_N2(:,2:size(elc_lad_N2,2))];

    E_elc_N  =  [h0Sp(2) + elc_lad_N(:,1), elc_lad_N(:,2:size(elc_lad_N,2))];

    WejN2p   =  elc_lad_N2p(:,9)*c*h;
    E_elc_N2p=  [h0Sp(3) + (1./exp(WejN2p/kb/Te-1)).*WejN2p + elc_lad_N2p(:,1), elc_lad_N2p(:,2:size(elc_lad_N2p,2))];

    E_elc_Np =  [h0Sp(4) + elc_lad_Np(:,1), elc_lad_Np(:,2:size(elc_lad_Np,2))];  

    E_e      =  h0Sp(5);
% 10000 K
eq_N2=0.26114; eq_N=0.7339; eq_N2p=4.7594e-4; eq_Np=2.0067e-3; eq_e=2.4826e-3;
rho=1.9999;
meanmolw=0.017637;

%7000 K
% eq_N2=0.90369; eq_N=0.096255; eq_N2p=1.8947e-5; eq_Np=7.6841e-6; eq_e=2.6631e-5;
% rho=4.4113;
% meanmolw=0.026665;

mol=rho/meanmolw;
num=mol*NA;
n_N2=eq_N2*num; n_N=eq_N*num; n_N2p=eq_N2p*num; n_Np=eq_Np*num; n_e=eq_e*num; 

N2_ion=n_N2p*n_e/n_N2;
% N2_ION2=par_elc_N2p(1)*par_e/par_elc_N2(1)*exp(-(h0Sp(3)+h0Sp(5)-h0Sp(1))/kb/Ttr);
% N2_ION4=par_Sp(3)*par_e/par_Sp(1)*exp(-(h0Sp(3)+h0Sp(5)-h0Sp(1))/kb/Ttr);

N2_ION=par_elc_N2p(1)*par_e/par_elc_N2(1)*exp(-(E_elc_N2p(1,1)-E_elc_N2(1,1))/kb/Ttr);

N_ion=n_Np*n_e/n_N;
N_ION =elc_lad_Np(1,2)*par_e/elc_lad_N(1,2)*exp(-(h0Sp(4)-h0Sp(2))/kb/Ttr);
N_ION2=par_elc_Np(1)*par_e/par_elc_N(1)*exp(-(E_elc_Np(1,1)-E_elc_N(1,1))/kb/Te);

N2_diss=n_N*n_N/n_N2;
N2_DISS=par_elc_N(1)*par_elc_N(1)/par_elc_N2(1)*exp(-(2*E_elc_N(1,1)-E_elc_N2(1,1))/kb/Ttr);

a=1;