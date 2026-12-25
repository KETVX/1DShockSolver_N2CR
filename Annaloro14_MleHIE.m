function kf=Annaloro14_MleHIE(Ttr, ...
                    mass_rec, E_rec, A1,S1,gu1,pn1, ... % product energy
                    mass_col, E_pro, A2,S2,gu2,pn2)

    % 2014 Annaloro analytical expression for rates not included
    % in the papers (Eq.7)
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    deltaE=E_pro-E_rec; % Threshold energy

    xmin=deltaE/kb/Ttr; 
    miu=mass_rec*mass_col/(mass_rec+mass_col); % Reduced mass
    %A=7.01e21; % m2*eV2
    D=1.8e-58; % m2*J2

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
        fij = 1e-1;
    else
        fij = 1e-3;
    end


    kf=sqrt(8*kb*Ttr/pi/miu)*D*fij/deltaE/deltaE*(2+xmin)/xmin*exp(-xmin);
%     end
end