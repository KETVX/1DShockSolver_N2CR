function [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv_N2X,Te,Hh0,He0,U,k,rootSeparation]=...
            get_gas(y,U,Ttr,Tv,Te,SD,Moms,varargin)
%GET_GAS Recover primitive variables from the conserved fluxes.
%
% The conservation equations are linear in temperature and quadratic in
% velocity, so they can be inverted analytically.  This avoids the old,
% poorly scaled finite-difference Newton solve at low electron density.

    NA=6.02214076e23;
    kb=1.380649e-23;
    Runi=NA*kb;
    molwSp=[0.0280134;0.0140067;0.0280129;0.0140062;0.0005486e-3];
    freSp=[5/2;3/2;5/2;3/2;3/2];
    h0Molar=[0;472440;1509509;1881903;0];

    y=y(:);
    allowTrialFallback=~isempty(varargin);
    oldU=U;
    oldTe=Te;
    rootSeparation=NaN;
    UHh0=y(end-1);
    UHe0=y(end);

    % Species molar fluxes (mol/m^2/s) do not depend on the unknown U.
    Flux_N2vib = y(1:SD.list(1));
    Flux_N2elc = y(SD.list(1)+1:SD.list(2));
    Flux_Nelc  = y(SD.list(2)+1:SD.list(3));
    Flux_N2pelc= y(SD.list(3)+1:SD.list(4));
    Flux_Npelc = y(SD.list(4)+1:SD.list(5));
    Flux_e     = y(end-2);
    if allowTrialFallback
        % Implicit solvers evaluate rejected predictor/Newton states.  Keep
        % thermodynamic closures defined there so the solver can reduce its
        % step; accepted states are still validated by the caller below.
        Flux_N2vib=max(Flux_N2vib,0);
        Flux_N2elc=max(Flux_N2elc,0);
        Flux_Nelc=max(Flux_Nelc,0);
        Flux_N2pelc=max(Flux_N2pelc,0);
        Flux_Npelc=max(Flux_Npelc,0);
        Flux_e=max(Flux_e,0);
    end
    FluxSp=[sum(Flux_N2vib)+sum(Flux_N2elc(2:end));...
            sum(Flux_Nelc);sum(Flux_N2pelc);sum(Flux_Npelc);Flux_e];

    if ~allowTrialFallback && (any(~isfinite(FluxSp)) || ...
            any(FluxSp < -1e-12*max(1,max(abs(FluxSp)))))
        error('get_gas:InvalidSpeciesFlux',...
              'ODE produced a non-finite or materially negative species flux.');
    end
    FluxSp=max(FluxSp,0); % remove roundoff-sized negative totals only

    heavyMassFlux=sum(FluxSp(1:4).*molwSp(1:4));
    totalMassFlux=heavyMassFlux+FluxSp(5)*molwSp(5);
    heavyMolarFlux=sum(FluxSp(1:4));

    % Level ratios, and therefore Tv, are independent of U.
    Tv_N2X=get_Tvib(Flux_N2vib,SD.vib_lad_N2(:,1),Tv);

    formationFlux=sum(FluxSp(1:4).*h0Molar(1:4));
    internalFlux=calc_Eve(Tv_N2X,...
        Flux_N2vib,Flux_N2elc,Flux_Nelc,Flux_N2pelc,Flux_Npelc,...
        SD.vib_lad_N2,SD.elc_lad_N2,SD.elc_lad_N,SD.elc_lad_N2p,SD.elc_lad_Np);
    heavyCpFlux=Runi*sum((freSp(1:4)+1).*FluxSp(1:4));
    if heavyCpFlux<=0 || ~isfinite(heavyCpFlux)
        if allowTrialFallback
            [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,...
                Hh0,He0,k]=fallbackState();
            return
        end
        error('get_gas:InvalidHeavyFlux','Heavy-particle heat-capacity flux is not positive.');
    end

    % Ttr = heavyTemperatureConstant - heavyTemperatureU2*U^2.
    heavyTemperatureConstant=(UHh0-formationFlux-internalFlux)/heavyCpFlux;
    heavyTemperatureU2=heavyMassFlux/(2*heavyCpFlux);

    electronPresent=Flux_e>max(1e-30,1e-14*heavyMolarFlux) && UHe0~=0;
    if electronPresent
        % UHe0 = Flux_e*(5/2*R*Te + me*U^2/2).
        electronTemperatureConstant=UHe0/(2.5*Runi*Flux_e);
        electronTemperatureU2=molwSp(5)/(5*Runi);
    else
        electronTemperatureConstant=oldTe;
        electronTemperatureU2=0;
    end

    % Momentum becomes momentumU*U^2 - Moms*U + momentumOverU = 0.
    momentumOverU=Runi*(heavyMolarFlux*heavyTemperatureConstant + ...
                         Flux_e*electronTemperatureConstant);
    momentumU=totalMassFlux-Runi*(heavyMolarFlux*heavyTemperatureU2 + ...
                                   Flux_e*electronTemperatureU2);
    discriminant=Moms^2-4*momentumU*momentumOverU;
    discriminantScale=max(Moms^2,4*abs(momentumU*momentumOverU));
    if discriminant<0 && discriminant>=-1e-12*max(discriminantScale,1)
        discriminant=0;
    end
    if momentumU<=0 || discriminant<0 || ~isfinite(discriminant)
        if allowTrialFallback
            [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,...
                Hh0,He0,k]=fallbackState();
            return
        end
        error('get_gas:NoPhysicalRoot',...
              'Conservation equations have no physical real velocity root.');
    end

    rootsU=[(Moms+sqrt(discriminant))/(2*momentumU);...
            (Moms-sqrt(discriminant))/(2*momentumU)];
    rootSeparation=sqrt(discriminant)/momentumU;
    candidateTtr=heavyTemperatureConstant-heavyTemperatureU2*rootsU.^2;
    candidateTe=electronTemperatureConstant-electronTemperatureU2*rootsU.^2;
    physical=isfinite(rootsU) & rootsU>0 & candidateTtr>0 & candidateTe>0;
    if ~any(physical)
        if allowTrialFallback
            [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,...
                Hh0,He0,k]=fallbackState();
            return
        end
        error('get_gas:NoPhysicalRoot',...
              'Conservation equations have no positive-temperature velocity root.');
    end
    rootsU(~physical)=NaN;
    [~,rootIndex]=min(abs(rootsU-oldU),[],'omitnan');
    U=rootsU(rootIndex);
    Ttr=candidateTtr(rootIndex);
    if electronPresent
        Te=candidateTe(rootIndex);
    else
        Te=oldTe;
    end
    k=0;

    Mol_N2vib = Flux_N2vib/U;
    Mol_N2elc = Flux_N2elc/U;
    Mol_Nelc  = Flux_Nelc/U;
    Mol_N2pelc= Flux_N2pelc/U;
    Mol_Npelc = Flux_Npelc/U;
    Mol_e     = Flux_e/U;
    Hh0=UHh0/U;
    He0=UHe0/U;

    function [n2v,n2e,ne,n2pe,npe,el,hh,he,iterations]=fallbackState()
        U=oldU;
        Te=oldTe;
        n2v=Flux_N2vib/U;
        n2e=Flux_N2elc/U;
        ne=Flux_Nelc/U;
        n2pe=Flux_N2pelc/U;
        npe=Flux_Npelc/U;
        el=Flux_e/U;
        hh=UHh0/U;
        he=UHe0/U;
        iterations=-1;
    end
end
