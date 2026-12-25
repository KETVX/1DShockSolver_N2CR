function [Sor_N2vib_BB, Sor_BB, Radi_BB, QR] = BB_Cal_molecule( ...
        data_BB,Ttr,Tv_exc,Te, ...
        Yu,Yl,vumax,vlmax,eladu,eladl, ...
        E_vib,num_N2vib, ...
        E_elc_lad,num_elc, ...
        numSp,massSp,species)
% Molecular bound-bound radiation.
% Each vibrational transition vu -> vl is calculated separately:
%   rate = n_upper(vu)*A(vu,vl)
%   QR   = sum(rate*photon_energy)

    kb = 1.380649e-23;

    vu = size(data_BB,1);
    vl = size(data_BB,2);
    data_BB(isnan(data_BB)) = 0;

    % Vibrational energies relative to v=0.
%     Evu = cal_Ev(Yu,vu);
%     Evl = cal_Ev(Yl,vl);
% 
%     Evu = Evu-Evu(1);
%     Evl = Evl-Evl(1);

    h = 6.62607015e-34;
    c = 2.99792458e10;
    eps_u = Yu(1)*h*c;
    eps_l = Yl(1)*h*c;
    Evu = (0:vu-1)'.*eps_u;
    Evl = (0:vl-1)'.*eps_l;

    % Distribute the total upper electronic-state population over its
    % vibrational levels using a Boltzmann distribution at Tv_exc.
    par_vib_upper = exp(-Evu./kb./Tv_exc);
    par_vib_upper = par_vib_upper./sum(par_vib_upper);
    num_upper = num_elc(eladu).*par_vib_upper;

    QR = 0;
    Sor_BB = zeros(size(E_elc_lad,1),1);
    Sor_N2vib_BB = zeros(length(E_vib),1);
    Radi_BB = zeros(900,10);
    escape = 1.0;

    for i = 1:vu
        for j = 1:vl
            % Number of radiative transitions per unit volume and time.
            change = data_BB(i,j)*escape*num_upper(i);

            if strcmp(species,'N2') && eladl == 1
                % Transition into a resolved N2(X,v) level.
                Eij = Evu(i)+E_elc_lad(eladu,1) ...
                    -E_vib(j,1)-E_elc_lad(eladl,1);

                Sor_N2vib_BB(j) = Sor_N2vib_BB(j)+change;
                Sor_BB(eladu) = Sor_BB(eladu)-change;
            else
                % Transition between two aggregate electronic states.
                Eij = Evu(i)+E_elc_lad(eladu,1) ...
                    -Evl(j)-E_elc_lad(eladl,1);

                Sor_BB(eladu) = Sor_BB(eladu)-change;
                Sor_BB(eladl) = Sor_BB(eladl)+change;
            end

            % Branch-resolved radiative power [W/m^3].
            QR = QR+change*Eij;
        end
    end
end
