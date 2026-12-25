function mocInlet = exportMOCInletSnapshot( ...
        Gas,SpecData,xRequested,shockSpeed,filename)
%EXPORTMOCINLETSNAPSHOT Save one complete CR-shock state for the MOC solver.

    validateattributes(xRequested,{'numeric'},{'scalar','finite','nonnegative'});
    validateattributes(shockSpeed,{'numeric'},{'scalar','finite','positive'});
    [distance,index] = min(abs(Gas.xlist-xRequested));
    spacingScale = max([abs(xRequested),max(abs(Gas.xlist)),1]);
    if distance > 1.0e-10*spacingScale
        error('exportMOCInletSnapshot:MissingStation', ...
            'No CR-shock station is available at x=%.12g m.',xRequested);
    end

    molarDensity = [Gas.Mol_N2vib(index,:), ...
        Gas.Mol_N2elc(index,2:end),Gas.Mol_Nelc(index,:), ...
        Gas.Mol_N2pelc(index,:),Gas.Mol_Npelc(index,:),Gas.Mol_e(index)];
    % Use the same charged-species molar masses as the MOC NASA9
    % thermodynamic database. The CR solver's rounded masses are retained
    % below as metadata, while molar populations remain unchanged.
    mocMW = [0.0280134,0.0140067,0.0280128514201, ...
        0.0140061514201,5.48579909065e-7];
    levelMW = [ ...
        mocMW(1)*ones(1,SpecData.nl_vib_N2+SpecData.nl_elc_N2-1), ...
        mocMW(2)*ones(1,SpecData.nl_elc_N), ...
        mocMW(3)*ones(1,SpecData.nl_elc_N2p), ...
        mocMW(4)*ones(1,SpecData.nl_elc_Np),mocMW(5)];
    rho = sum(molarDensity.*levelMW);
    if ~isfinite(rho) || rho <= 0 || any(~isfinite(molarDensity)) || ...
            any(molarDensity < 0)
        error('exportMOCInletSnapshot:InvalidPopulation', ...
            'The selected CR-shock populations are nonphysical.');
    end
    YLevel = molarDensity.*levelMW/rho;
    levelNames = makeLevelNames(SpecData);
    q = levelIndices(SpecData);
    YSpecies = [sum(YLevel([q.N2vib,q.N2exc])),sum(YLevel(q.N)), ...
        sum(YLevel(q.N2p)),sum(YLevel(q.Np)),YLevel(q.e)];
    electronCv = 1.5*Gas.Runi/mocMW(5);
    ee = YSpecies(5)*electronCv*Gas.Te(index);
    laboratoryVelocity = shockSpeed-Gas.U(index);
    if ~isfinite(laboratoryVelocity) || laboratoryVelocity <= 0
        error('exportMOCInletSnapshot:InvalidLaboratoryVelocity', ...
            'shockSpeed-Gas.U must be positive.');
    end
    if ~isfinite(Gas.QR(index)) || Gas.QR(index) < 0
        error('exportMOCInletSnapshot:InvalidRadiation', ...
            'The selected radiative power loss must be finite and nonnegative.');
    end

    mocInlet.schemaVersion = 2;
    mocInlet.description = ...
        'State-resolved quasi-steady post-shock inlet for Cartesian MOC';
    mocInlet.xRequested = xRequested;
    mocInlet.x = Gas.xlist(index);
    mocInlet.index = index;
    mocInlet.Ttr = Gas.Ttr(index);
    mocInlet.Tv = Gas.Tv_avg(index);
    mocInlet.Te = Gas.Te(index);
    mocInlet.T_elc_avg = rowOrEmpty(Gas,'T_elc_avg',index);
    mocInlet.T_N2exclev = firstAvailableRow(Gas,{'T_N2exclev','T_N2elc'},index);
    mocInlet.T_N2pexclev = firstAvailableRow(Gas,{'T_N2pexclev','T_N2pelc'},index);
    mocInlet.T_N2elc = rowOrEmpty(Gas,'T_N2elc',index);
    mocInlet.T_N2pelc = rowOrEmpty(Gas,'T_N2pelc',index);
    mocInlet.p = Gas.P(index);
    mocInlet.ph = Gas.Ph(index);
    mocInlet.pe = Gas.Pe(index);
    mocInlet.rho = rho;
    mocInlet.rhoFromShockRoundedMasses = sum(molarDensity.*[ ...
        Gas.molwSp(1)*ones(1,SpecData.nl_vib_N2+SpecData.nl_elc_N2-1), ...
        Gas.molwSp(2)*ones(1,SpecData.nl_elc_N), ...
        Gas.molwSp(3)*ones(1,SpecData.nl_elc_N2p), ...
        Gas.molwSp(4)*ones(1,SpecData.nl_elc_Np),Gas.molwSp(5)]);
    mocInlet.molarMassDatabase = mocMW;
    mocInlet.shockSpeed = shockSpeed;
    mocInlet.shockFrameVelocity = Gas.U(index);
    mocInlet.laboratoryVelocity = laboratoryVelocity;
    mocInlet.YLevel = YLevel;
    mocInlet.YSpecies = YSpecies;
    mocInlet.levelMolarDensity = molarDensity;
    mocInlet.levelNumberDensity = molarDensity*Gas.NA;
    mocInlet.levelNames = levelNames;
    mocInlet.ee = ee;
    mocInlet.Qrad = Gas.QR(index);
    mocInlet.heavyTotalEnthalpyDensity = Gas.Hh0(index);
    mocInlet.electronTotalEnthalpyDensity = Gas.He0(index);
    mocInlet.momentumFlux = Gas.Moms;
    mocInlet.units = struct('x','m','temperature','K','pressure','Pa', ...
        'density','kg/m^3','velocity','m/s','Qrad','W/m^3', ...
        'levelMolarDensity','mol/m^3','levelNumberDensity','1/m^3', ...
        'ee','J/kg-mixture','T_elc_avg','K', ...
        'T_N2exclev','K','T_N2pexclev','K');

    outputDirectory = fileparts(filename);
    if ~isempty(outputDirectory) && ~isfolder(outputDirectory)
        mkdir(outputDirectory);
    end
    save(filename,'mocInlet','-v7.3');
end

function q = levelIndices(s)
    first = 1;
    q.N2vib = first:first+s.nl_vib_N2-1; first = q.N2vib(end)+1;
    q.N2exc = first:first+s.nl_elc_N2-2; first = q.N2exc(end)+1;
    q.N = first:first+s.nl_elc_N-1; first = q.N(end)+1;
    q.N2p = first:first+s.nl_elc_N2p-1; first = q.N2p(end)+1;
    q.Np = first:first+s.nl_elc_Np-1; first = q.Np(end)+1;
    q.e = first;
end

function names = makeLevelNames(s)
    q = levelIndices(s);
    names = cell(1,q.e);
    for k=1:numel(q.N2vib), names{q.N2vib(k)}=sprintf('N2_X_v%d',k-1); end
    for k=1:numel(q.N2exc), names{q.N2exc(k)}=sprintf('N2_exc_%d',k); end
    for k=1:numel(q.N), names{q.N(k)}=sprintf('N_elc_%d',k); end
    for k=1:numel(q.N2p), names{q.N2p(k)}=sprintf('N2p_elc_%d',k); end
    for k=1:numel(q.Np), names{q.Np(k)}=sprintf('Np_elc_%d',k); end
    names{q.e}='e';
end

function values = rowOrEmpty(data,field,index)
    if isfield(data,field)
        values = data.(field)(index,:);
    else
        values = [];
    end
end

function values = firstAvailableRow(data,fields,index)
    values = [];
    for k=1:numel(fields)
        if isfield(data,fields{k})
            candidate = data.(fields{k})(index,:);
            if any(candidate~=0) || isempty(values)
                values = candidate;
            end
        end
    end
end
