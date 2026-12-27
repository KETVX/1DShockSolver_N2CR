close all;
clc; clear;

molwSp=[0.0280134, 0.0140067, 0.0280129, 0.0140062, 0.0005486e-3]; %kg/mol
NA=6.02214076e23; kb= 1.380649e-23; % J/K
Runi=NA*kb; % J/mol/K
RSp=Runi./molwSp;

%% %%%%%%%%%%%%%%%%%%%%% choose mode %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n=500;
mode=2;
x_output=0.16; % downstream distance exported to the MOC inlet snapshot, m
moc_inlet_filename=fullfile('Data','MOC_inlet_x0p16m_6880.mat');          

%------ freestream condition ------------%
if mode==1   
    x_min=1e-4; 
    x_max=1e0;
%     xlist=linspace(x_min,x_max,n);
    xlist=logspace(log10(x_min),log10(x_max),n);

%------ freestream shock condition ------------%
elseif mode==2 
%     x_min=1e-11; 
%     x_max=2e-2;
    x_min=5e-9; 
    x_max=2e-1;
    xlist=logspace(log10(x_min),log10(x_max),n);

end
xlist=unique([0, xlist, x_output]);
n=numel(xlist)-1;
nSp=5;
%% 
%%%%%%%%%%%%%%%%%%%%%% Load spectoscopy data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
SpecData=Load_SpectrumData('Energy_ladders');

%%%%%%%%%%%%%%%%%% Load elementary reaction data %%%%%%%%%%%%%%%%%%%%%%%
CollPro=Load_Collisional_processes('Database');

%%%%%%%%%%%%%%%%%% Load Radiative data %%%%%%%%%%%%%%%%%%%%%%%
RadiPro=Load_Radiative_processes('Radiative transitions');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Gas=Allocate_variables(SpecData,n); Gas.xlist=xlist;

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%% initial conditions %%%%%%%%%%%%%%%%%%%%%%%%%%%
if mode==1
%%%%%%%%%%%%%%%  Freestream condition %%%%%%%%%%%%%
    Gas.U(1)   =7000; Gas.Ttr(1) =8000;  Gas.Tvee(1)  =8000; Gas.Den(1) =0.02;
    Gas.MasfSp(1,:)=[0 0.25 0.25 0.25 0];
%     Gas.U(1)   =7167.57; Gas.Ttr(1) =3747; Gas.Tvee(1)  =5497; Gas.Den(1) =0.004885;
%     Gas.MasfSp(:,1)=[0 0.44733 6.8e-6 1.443e-4 6.037e-9];

    Gas.MasfSp(1,1)=1-sum(MasfSp(1,2:nSp));
    Gas.Tv_avg(1)=Gas.Tvee(1); Gas.Te(1)=Gas.Tvee(1);
    unitmass_moltotal=sum(Gas.MasfSp(1,:)./molwSp);
    Gas.MolfSp(1,:)= Gas.MasfSp(1,:)./molwSp/unitmass_moltotal;
    Gas.MolSp(1,:) = Gas.Den(1).*Gas.MasfSp(1,:)./molwSp;
    Gas.NumSp(1,:) = Gas.MolSp(1,:).*NA;

%%%%%%%%%%%%%%%  Freestream for Rankine Hugoniot relations %%%%%%%%%%%%%%%%
elseif mode==2
%     Uinf = 7000;  Tinf = 298;  Pinf = 100;
%     Uinf = 10798; Tinf = 274;  Pinf = 54;           % 2014 Annaloro
%     Uinf = 4700;  Tinf = 298;  Pinf = 20;           % fai 800 Zhang SH  

%     Uinf = 7400;  Tinf = 298;  Pinf = 73.022;       % T6s477 2024 Collen 
%     Uinf = 6.65e3;Tinf = 298;  Pinf = 89.95;        % T6s492 2024 Collen 

%     Uinf = 10.04e3; Tinf = 298; Pinf = 0.2*133.322; % EAST T62s02 2019 Cruden 
%     Uinf = 8.70e3; Tinf = 298; Pinf = 0.2*133.322;  % EAST T62s06 2019 Cruden  
%     Uinf = 10.34e3; Tinf = 298; Pinf = 0.2*133.322; % EAST T62s29 2019 Cruden  
%     Uinf = 7.15e3; Tinf = 298;   Pinf = 0.2*133.322;% EAST T62s37 2022 Augustin 

    Uinf = 6.88e3; Tinf = 293; Pinf = 200; 
%     Uinf = 6.95e3; Tinf = 293; Pinf = 200;  %Y4
%     Uinf = 6.947e3; Tinf = 293; Pinf = 200; %Y410
%     Uinf = 6.899e3; Tinf = 293; Pinf = 200; %X20
%     Uinf = 6.793e3; Tinf = 293; Pinf = 200; %X40



%     Uinf = 10.68e3; Tinf = 300; Pinf = 0.2*133; 
%     Uinf = 10.6e3; Tinf = 274; Pinf = 54; % EAST T62s29 2019 Cruden  
%     Uinf = 6.60e3; Tinf = 298;  Pinf = 200;         % 2024 Tang
%     Uinf = 8.95e3; Tinf = 298;   Pinf = 1110;       % 2024 Tang

    Gamma = 1.4; Rinf=RSp(1); 
    ainf=(Gamma*Rinf*Tinf)^0.5; 
    Deninf = Pinf/(Rinf*Tinf); Minf = Uinf/(ainf);
    
    %  freestream massfraction: pure N2
    Gas.MasfSp(1,:)=[1, 0, 0, 0, 0];
    unitmass_moltotal=sum(Gas.MasfSp(1,:)./molwSp);
    
    %Gas properties behind the shock
    Dens = Deninf*Minf*Minf*(Gamma+1)/((Gamma-1)*Minf*Minf+2);%density
    Ps   = Pinf*(1+2*(Gamma/(Gamma+1))*(Minf*Minf-1));
    Ts   = Ps/(Dens*RSp(1));
    Us   = Deninf*Uinf/Dens;
    Vsound_s=sqrt(Gamma*Ts*RSp(1));
    Ms   = Us/Vsound_s;
    Moms = Dens*Us*Us+Ps; % Momentum conservation
    Gas.Den(1) = Dens; Gas.U(1) = Us; Gas.Ttr(1)=Ts; Gas.Tv_avg(1)=Tinf; Gas.Te(1)=Tinf;
    
    Gas.MolfSp(1,:)= Gas.MasfSp(1,:)./molwSp/unitmass_moltotal;
    Gas.MolSp(1,:) = Gas.Den(1).*Gas.MasfSp(1,:)./molwSp;
    Gas.NumSp(1,:) = Gas.MolSp(1,:).*NA;
    
end

%%%%%%%%%%%%% Boltzmann distribution for initial condition %%%%%%%%%%%%%
Gas=Boltzmann_all(Gas,SpecData);

%%%%%%%%%%%%% Assign values using mole density and mole fraction %%%%%%%%
Gas=Update_gas(Gas,SpecData,1);

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% 1D shock solver %%%%%%%%%%%%%%%%%%%

format=['Position: %d, Ttr=%10.4f, Tv=%10.4f, Tee=%10.4f,' ...
        'P=%10.4e, U=%10.4e, Mol_N2=%10.4e, Mol_N=%6.4f \n'];
fprintf(format,1,Gas.Ttr(1),Gas.Tv_avg(1),Gas.Te(1),Gas.P(1),Gas.U(1),...
        Gas.Mol_N2elc(1,1),Gas.Mol_Nelc(1,1));
t_total=0;
% Integrate in short continuous blocks.  This retains the robust continuation
% guesses used by the original code while avoiding a fresh numerical Jacobian
% at every single output point in the stiff region.
stiffStartIndex=min(146,numel(xlist));
currentIndex=1;
odeElapsedTotal=0;
while currentIndex<n+1
    if currentIndex<stiffStartIndex
        blockEnd=min([currentIndex+10,stiffStartIndex,n+1]);
        solver=@ode113;
        solverName='ode113';
    else
        blockEnd=min(currentIndex+5,n+1);
        solver=@ode15s;
        solverName='ode15s';
    end
    y0=[Gas.Mol_N2vib(currentIndex,:),Gas.Mol_N2elc(currentIndex,:),...
        Gas.Mol_Nelc(currentIndex,:),Gas.Mol_N2pelc(currentIndex,:),...
        Gas.Mol_Npelc(currentIndex,:),Gas.Mol_e(currentIndex),...
        Gas.Hh0(currentIndex),Gas.He0(currentIndex)]'.*Gas.U(currentIndex);
    % A scalar 1e-10 absolute tolerance is too loose for charged-species
    % fluxes that are O(1e-8) here.  Their ratio sets Te, so tolerance error
    % was amplified into the artificial temperature plateau.
    absTol=1e-18*ones(size(y0));
    absTol(end-1:end)=1e-8;
    options=odeset('AbsTol',absTol,'RelTol',1e-8,'Stats','on','BDF','on');
    odeTimer=tic;
    [xBlock,Yblock]=solver(@(x,y) ...
        Source_term(SpecData,CollPro,RadiPro,y,2,...
                    Gas.Ttr(currentIndex),Gas.Tv_avg(currentIndex),...
                    Gas.Te(currentIndex),Gas.U(currentIndex),Gas.Moms),...
                    xlist(currentIndex:blockEnd),y0,options);
    blockElapsed=toc(odeTimer);
    odeElapsedTotal=odeElapsedTotal+blockElapsed;
    fprintf('ODE block %d-%d elapsed: %.6f s (%s)\n',...
            currentIndex,blockEnd,blockElapsed,solverName);
    % With a two-element tspan MATLAB returns its internal adaptive mesh,
    % whereas a longer tspan returns values at the requested points.  The
    % final one-interval block therefore needs only its first/last states.
    if blockEnd==currentIndex+1 && size(Yblock,1)>2 && ...
            xBlock(end)==xlist(blockEnd)
        Yblock=Yblock([1,end],:);
    end
    if size(Yblock,1)~=blockEnd-currentIndex+1
        if ~isfolder('Data'), mkdir('Data'); end
        save('Data/Relaxation_N2CR_checkpoint.mat','Gas','currentIndex','blockEnd','Yblock');
        error('N2CRM:IncompleteODEBlock',...
              'ODE stopped inside block %d-%d after returning %d of %d requested points.',...
              currentIndex,blockEnd,size(Yblock,1),blockEnd-currentIndex+1);
    end

for i=currentIndex+1:blockEnd
    t_total=t_total+(xlist(i)-xlist(i-1))/Gas.U(i-1);
%-----------------------Iteration for gas properties----------------------%
    [Gas.Mol_N2vib(i,:),Gas.Mol_N2elc(i,:),Gas.Mol_Nelc(i,:),Gas.Mol_N2pelc(i,:),Gas.Mol_Npelc(i,:),Gas.Mol_e(i),...
     Gas.Ttr(i),Gas.Tv_avg(i),Gas.Te(i),Gas.Hh0(i),Gas.He0(i),Gas.U(i),k]=...
            get_gas(Yblock(i-currentIndex+1,:)',Gas.U(i-1),Gas.Ttr(i-1),Gas.Tv_avg(i-1),Gas.Te(i-1),...% gas properties 
                    SpecData,Moms); % conservation variables
 
    Gas.Mol_N2elc(i,1)=sum(Gas.Mol_N2vib(i,:));
    Gas.MolSp(i,:)=[sum(Gas.Mol_N2elc(i,:)), sum(Gas.Mol_Nelc(i,:)), sum(Gas.Mol_N2pelc(i,:)), sum(Gas.Mol_Npelc(i,:)), Gas.Mol_e(i)];
    Mol_total   = sum(Gas.MolSp(i,:));
    Gas.MolfSp(i,:)    = Gas.MolSp(i,:)./Mol_total;
    Gas.Mof_N2vib(i,:) = Gas.Mol_N2vib(i,:)./Mol_total;
    Gas.Mof_N2elc(i,:) = Gas.Mol_N2elc(i,:)./Mol_total;
    Gas.Mof_Nelc(i,:)  = Gas.Mol_Nelc(i,:)./Mol_total;
    Gas.Mof_N2pelc(i,:)= Gas.Mol_N2pelc(i,:)./Mol_total;
    Gas.Mof_Npelc(i,:) = Gas.Mol_Npelc(i,:)./Mol_total;
    Gas.Mof_e(i)       = Gas.Mol_e(i)./Mol_total;
    Gas=Update_gas(Gas,SpecData,i);

    if (mod(i,5)==0)
        format=['Position: %d, \n' ...
                'k=%d, X=%10.4e, T=%10.4e\n' ...
                'Ttr=%10.4f, \n' ...
                'Te=%10.4f, \n' ...
                'Tv_N2X=%10.4f, \n' ...
                'P=%10.4f, \n' ...
                'U=%10.4f, \n' ...
                'Molf_N2=%10.4e, Molf_N=%6.4e, Molf_N2+=%6.4e, Molf_N+=%6.4e, Molf_e=%6.4e\n' ];
        fprintf('--------------------------------------\n');
        fprintf(format,i,k,xlist(i),t_total,Gas.Ttr(i),Gas.Te(i),Gas.Tv_avg(i),Gas.P(i),Gas.U(i),Gas.MolfSp(i,:));
    end

    yCurrent=[Gas.Mol_N2vib(i,:),Gas.Mol_N2elc(i,:), ...
        Gas.Mol_Nelc(i,:),Gas.Mol_N2pelc(i,:),Gas.Mol_Npelc(i,:), ...
        Gas.Mol_e(i),Gas.Hh0(i),Gas.He0(i)]'.*Gas.U(i);
%     Source=Source_term_1DSource(SpecData,CollPro,RadiPro,yCurrent,i, ...
%         Gas.Ttr(i),Gas.Tv_avg(i),Gas.Te(i),Gas.U(i),Gas.Moms);
%     Source.Sor_e = Source.Sor_e_N2Ion + Source.Sor_e_NIon +Source.Sor_e_ET +Source.Sor_e_DR + Source.Sor_e_CE;
%     Gas.Sor_e_N2Ion(i)=Source.Sor_e_N2Ion;
%     Gas.Sor_e_NIon(i)=Source.Sor_e_NIon;
%     Gas.Sor_e_ET(i)=Source.Sor_e_ET;
%     Gas.Sor_e_DR(i)=Source.Sor_e_DR; 
%     Gas.Sor_e_CE(i)=Source.Sor_e_CE;
%     Gas.QR(i)=Source.QR;

end
    currentIndex=blockEnd;
end
fprintf('Total ODE elapsed: %.6f s\n',odeElapsedTotal);


%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%% Post processing %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Postpro(DenSp,Num_N2vib(:,i),Num_Nelc(:,i),U,P,xlist);
%                 1     2   3    4    5    6     
% Relaxation_N2CR=[xlist; P'; Pe'; U'; Ttr'; Te'; ...
% %               7-61       62-72     73-113     120-125     126-130   131
%               Mol_N2vib; Mol_N2elc; Mol_Nelc; Mol_N2pelc; Mol_Npelc; Mol_e';
% %              132-136    137-141
%               MolSp; MolfSp]';
% save('Data/Relaxation_N2CR.dat','Relaxation_N2CR','-ascii');
% AA=importdata('Relaxation_N2CR.mat');
% AA.xlist=xlist;
% save('10.34_26.6_EAST_T62s29.mat','AA');
if ~isfolder('Data'), mkdir('Data'); end
save('Data/Relaxation_N2CR.mat','Gas');
if mode==2
    mocInlet=exportMOCInletSnapshot( ...
        Gas,SpecData,x_output,Uinf,moc_inlet_filename);
    fprintf(['Exported MOC inlet at x=%.9g m: Ttr=%.9g K, Te=%.9g K, ', ...
        'p=%.9g Pa, rho=%.9g kg/m^3, Vlab=%.9g m/s, Qrad=%.9g W/m^3\n'], ...
        mocInlet.x,mocInlet.Ttr,mocInlet.Te,mocInlet.p,mocInlet.rho, ...
        mocInlet.laboratoryVelocity,mocInlet.Qrad);
end
