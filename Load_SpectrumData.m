function SpectrumData=Load_SpectrumData(filename)
    nSp=5;
%     h = 6.62607e-34; % J/Hz
%     c = 2.99792458e10; %cm/s
    cmntoJ=1.986e-23; % 1 cm-1
    eVtoJ=1.60217662e-19; % 1 eV
    eVtocmn=eVtoJ/cmntoJ; 
    list=zeros(nSp,1);
    NA=6.02214076e23;
    c = 2.99792458e10; % cm/s
    
    % N2 vibrational levels
    vib_lad = importdata([filename '/N2＆O2＆NO_vib_ladders.dat']);
    vib_lad_N2= zeros(length(vib_lad),2);
    vib_lad_N2(:,1)=vib_lad(:,2).*eVtoJ.*NA; % unit conversion to J/mol
    vib_lad_N2(:,1)=vib_lad_N2(:,1)-vib_lad_N2(1,1);
    vib_lad_N2(:,2)=1;
    nl_vib_N2=length(vib_lad_N2);
    list(1)=size(vib_lad_N2,1);
    
    % N2 electronic levels
    elc_lad_N2 = importdata([filename '/N2_elc_ladders.dat']);
    elc_lad_N2(:,1)=elc_lad_N2(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
    elc_lad_N2(:,5)=elc_lad_N2(:,5).*cmntoJ.*NA; % convert cm-1 to J/mol
    nl_elc_N2=size(elc_lad_N2,1); 
    list(2)=list(1)+size(elc_lad_N2,1);
    
    % N electronic levels
    elc_lad_N = importdata([filename '/N_elc_ladders.dat']);
    elc_lad_N(:,1)=elc_lad_N(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
    nl_elc_N=length(elc_lad_N);
    list(3)=list(2)+size(elc_lad_N,1);
    
    % N2+ electronic levels
    elc_lad_N2p = importdata([filename '/N2+_elc_ladders_Annaloro.dat']);
    elc_lad_N2p(:,1)=elc_lad_N2p(:,1).*eVtoJ.*NA; % convert eV to J/mol
    elc_lad_N2p(:,5)=elc_lad_N2p(:,5).*eVtoJ.*NA; % convert eV to J/mol
    elc_lad_N2p(:,9:size(elc_lad_N2p,2)-2)=elc_lad_N2p(:,9:size(elc_lad_N2p,2)-2).*eVtocmn; % convert eV to cm-1
    nl_elc_N2p=size(elc_lad_N2p,1);
    list(4)=list(3)+size(elc_lad_N2p,1);
    
    % N+ electronic levels
    elc_lad_Np= importdata([filename '/N+_elc_ladders.dat']);
    elc_lad_Np(:,1)=elc_lad_Np(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
    nl_elc_Np=length(elc_lad_Np);
    list(5)=list(4)+size(elc_lad_Np,1);
    SpectrumData=struct('vib_lad_N2',vib_lad_N2,'elc_lad_N2',elc_lad_N2,'elc_lad_N',elc_lad_N,...
                'elc_lad_N2p',elc_lad_N2p,'elc_lad_Np',elc_lad_Np,...
                'nl_vib_N2',nl_vib_N2,'nl_elc_N2',nl_elc_N2,'nl_elc_N',nl_elc_N,...
                'nl_elc_N2p',nl_elc_N2p,'nl_elc_Np',nl_elc_Np,'nSp',5,'list',list);
    SpectrumData.sigma=[2 1 2 1 1];
    SpectrumData.I = [1.400892E-39 0 1.449102E-39 0 0].*1e-7;  % moment of inertia kg*m^2
    SpectrumData.masswSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg
    SpectrumData.v_frq= [2330 0 2175 0 0].*c; % 1/cm * cm/s = 1/s =Hz
    SpectrumData.h0Sp=[0; 472440; 1509509; 1881903;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,
%     h0Sp=[0; 472680; 1509508; 1882128;  0]./NA;
    SpectrumData.DegSpNc=2;

end