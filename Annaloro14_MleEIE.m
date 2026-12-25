% 2014 Annaloro analytical expression for rates not included
% in the papers (Eq.5)
function kf=Annaloro14_MleEIE(Te, ...
                    E_rec, A1,S1,gu1,pn1, ... % product energy
                    E_pro, A2,S2,gu2,pn2)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    eVtoJ=1.60217662e-19; % 1 eV
    kb_eV=kb/eVtoJ;
    deltaE=E_pro-E_rec;
    xmin=deltaE/kb/Te;
    deltaE_eV=deltaE/eVtoJ;
    me=9.10956e-31;
    % selection rule
    allowed = true;

    % 1. spin selection rule
    if S1 ~= S2
        allowed = false;
    end
    % 2. orbital angular momentum projection
    if abs(A1-A2) > 1
        allowed = false;
    end
    % 3. homonuclear molecule: g <-> u
    if gu1 == gu2
        allowed = false;
    end
    % 4. Sigma <-> Sigma reflection symmetry
    if A1 == 0 && A2 == 0
        if pn1 ~= pn2
            allowed = false;
        end
    end

    if allowed
        eta_max=50*power(deltaE_eV/10,1.812);
        % This empirical fit is meaningful only when the fitted cross-section
        % maximum lies above the excitation threshold.  Applying it to small
        % gaps between excited states can give eta_max < deltaE; then b is
        % negative and Eq. (5) has a non-physical pole at b = -1.  Such a
        % transition is outside the fit's domain and must not be invented.
        if deltaE <= 0 || eta_max <= deltaE_eV
            kf=0;
            return;
        end
        xmax=eta_max/kb_eV/Te;
        b=2.22/(xmax-xmin);
        sigma_max=1e-20*exp(-power(deltaE_eV/8.83,4.445)); % m2
%         if deltaE<=0
%             kf=0;
%         else
        kf=sqrt(8*kb*Te/pi/me)*sigma_max*b*...
        ((b+1)*xmin+b+2)/(b+1)/(b+1)*exp(-xmin); % m3/s
    else
        eta_max=1.12*deltaE_eV+5;
        xmax=eta_max/kb_eV/Te;
        b=1+1/(xmax-xmin);
        sigma_max=2e-21; % m2
        kf=sqrt(8*kb*Te/pi/me)*sigma_max*(b*xmin+2)/...
           b/b/b/(xmax-xmin)*exp(1-xmin); % m3/s
    end

end
