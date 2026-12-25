% 2014 Annaloro analytical expression for dissociation rates considering 
% vibrational excitation (Pop Eq.5)
function kf=MMT_MleHID(Tv, Ttr, thetav, Ed, collision, kdisA)
    kb= 1.380649e-23; % J/K
    switch collision
        case 'N2N2'
            alphaU=0.3868; Ustar=254556; TD=117529;
        case 'N2N'
            alphaU=0.3668; Ustar=478708; TD=113957;
    end

    % MMT model
    QT=@(x)(1-exp(-TD/x))/(1-exp(-thetav/x));
    U=1/( alphaU/Ttr+1/Ustar );

    % MT model
%     QT=@(x)1/(1-exp(-thetav/x));
%     U=Ed/3/kb;

    TF=1/(1/Tv-1/Ttr-1/U);

    Zneq=QT(Ttr)*QT(TF)/QT(Tv)/QT(-U);


%     rr=exp(log(0.5)*(nA*nB/nAB/Keq));
%     alphaNB=min(rr,1);
    alphaNB=1;

    kf=alphaNB*Zneq*kdisA;

end
