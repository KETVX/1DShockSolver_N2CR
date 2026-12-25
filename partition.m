function Status=...
    partition(Ttr,Tv,Tv_exc,Te,SD,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np)

%----------------convert the energy ladders to J/particle-----------------%
%     NA=6.02214076e23;
%     vib_lad_N2(:,1) = vib_lad_N2(:,1) *(1/NA);
%     elc_lad_N2(:,1) = elc_lad_N2(:,1) *(1/NA);
%     elc_lad_N(:,1)  = elc_lad_N(:,1)  *(1/NA);
%     elc_lad_N2p(:,1)= elc_lad_N2p(:,1)*(1/NA);
%     elc_lad_Np(:,1) = elc_lad_Np(:,1) *(1/NA);

%-------------------------------------------------------------------------%
    h = 6.62607e-34;  % J/HZ
    kb= 1.380649e-23; % J/K
    c = 2.99792458e10; % cm/s
    NA=6.02214076e23;
    cmntoJ=1.986e-23; % 1 cm-1
    sigma=[2 1 2 1 1];
    I = [1.400892E-39 0 1.449102E-39 0 0].*1e-7;  % moment of inertia kg*m^2
    masswSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg
%     v_frq= [2330 0 2175	0 0].*c; % 1/cm * cm/s = 1/s =Hz
    h0Sp=[0; 472440; 1509509; 1881903;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,
%     h0Sp=[0; 472680; 1509508; 1882128;  0]./NA;
    DegSpNc=2;
%-------------------------------------------------------------------------%   

    Qtrans=power(2*pi*masswSp.*kb*Ttr/h/h,1.5); 
%-------------------------------------------------------------------------%

%     Qrot=8*pi*pi*I.*kb*Ttr/h/h./sigma;
%     Qrot_N2=Qrot(1);
%     Qrot_N2p=Qrot(3);

    Be_N2=elc_lad_N2(:,16);
    Qrot_N2=(Ttr./(1.4388.*Be_N2))./DegSpNc; % 1.4388=h*c/kb (cm)
    
    Be_N2p=elc_lad_N2p(:,16);
    Qrot_N2p=(Ttr./(1.4388.*Be_N2p))./DegSpNc; % 1.4388=h*c/kb (cm)

%-------------------------------------------------------------------------%

%     Qvib_N2=zeros(size(elc_lad_N2,1),1);
%     for i=1:size(elc_lad_N2,1)
%         vmax=elc_lad_N2(i,7);
%         Y=[elc_lad_N2(i,9); elc_lad_N2(i,10); elc_lad_N2(i,11); elc_lad_N2(i,12)];
%         Ev=cal_Ev(Y,vmax);
%         Qvib_N2(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
%     end
% 
%     Qvib_N2(1)=sum(exp(-(vib_lad_N2(:,1)-vib_lad_N2(1,1))./kb/Tv));
% 
%     Qvib_N2p=zeros(size(elc_lad_N2p,1),1);
%     for i=1:size(elc_lad_N2p,1)
%         vmax=elc_lad_N2p(i,7);
%         Y=[elc_lad_N2p(i,9); elc_lad_N2p(i,10); elc_lad_N2p(i,11); elc_lad_N2p(i,12) ];
%         Ev=cal_Ev(Y,vmax);
%         Qvib_N2p(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
%     end

    thetav_N2=elc_lad_N2(:,9)*c*h/kb;
    Qvib_N2=1./(1-exp(-thetav_N2./Tv_exc));
    Qvib_N2(1)=sum(exp(-(vib_lad_N2(:,1)-vib_lad_N2(1,1))./kb/Tv));

    thetav_N2p=elc_lad_N2p(:,9)*c*h/kb;
    Qvib_N2p=1./(1-exp(-thetav_N2p./Tv_exc));
    
%-------------------------------------------------------------------------%

    Status=struct();
% partition functions of individe states
%%{
    % N2 vibrational elc_degeneracy*vib_degeneracy**Qtrans*Qrot
    % only translational and rotational partition functions are needed to be 
    % considered sicne N2(X,v) is vibrationally specific
    Status.par_vib_N2=elc_lad_N2(1,2)*1.0*Qrot_N2(1)*Qtrans(1);

    % N2 electronic elc_degeneracy*Qvib*Qtrans*Qrot
    % only translational, rotational, and vibrational partition functions, 
    % and degeneracy of electronic states are needed to be considered sicne 
    % N2(X,v) is vibrationally specific
    Status.par_elc_N2=elc_lad_N2(:,2).*Qvib_N2.*Qrot_N2.*Qtrans(1);

    % N electronic elc_degeneracy*Qtrans
    Status.par_elc_N=elc_lad_N(:,2).*Qtrans(2);

    % N2p electronic elc_degeneracy*Qvib*Qrot*Qtrans
    Status.par_elc_N2p=elc_lad_N2p(:,2).*Qvib_N2p.*Qrot_N2p.*Qtrans(3);

    % Np electronic elc_degeneracy*Qtrans
    Status.par_elc_Np=elc_lad_Np(:,2).*Qtrans(4);

    Status.par_e=2*power(2*pi*masswSp(5)*kb*Te/h/h,1.5);

%}

    Status.par_Sp(1)=sum(Status.par_elc_N2);
    Status.par_Sp(2)=sum(Status.par_elc_N);
    Status.par_Sp(3)=sum(Status.par_elc_N2p);
    Status.par_Sp(4)=sum(Status.par_elc_Np);
    Status.par_Sp(5)=Status.par_e;


    Status.E_vib_N2 =  [h0Sp(1) + vib_lad_N2(:,1), vib_lad_N2(:,2:size(vib_lad_N2,2))];

    Status.E_elc_N2 =  [h0Sp(1) + elc_lad_N2(:,1), elc_lad_N2(:,2:size(elc_lad_N2,2))];

    Status.E_elc_N  =  [h0Sp(2) + elc_lad_N(:,1), elc_lad_N(:,2:size(elc_lad_N,2))];

    Status.E_elc_N2p=  [h0Sp(3) + elc_lad_N2p(:,1), elc_lad_N2p(:,2:size(elc_lad_N2p,2))];

    Status.E_elc_Np =  [h0Sp(4) + elc_lad_Np(:,1), elc_lad_Np(:,2:size(elc_lad_Np,2))];  

    Status.E_e      =  0;

end
