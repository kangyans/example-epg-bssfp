function Iss = epg_bssfp(FAs, T1, T2, TR)
    nRF = length(FAs);
    nPRE = 200;

    P = zeros(3, 2*nRF);
    P(3,1) = 1;

    PreAlpha = FAs(1) / 2;
    P = epg_rf(P, PreAlpha, pi);

    P = epg_grelax(P, T1, T2, TR/2, 0, 0, 0);

    
    tRF = nPRE + nRF;
    S = zeros(tRF, 1);

    for k = 1:tRF
        if k <= nPRE
            alpha = FAs(1);
        else
            alpha = FAs(k - nPRE);
        end

        if mod(k,2) == 1
            rf_phase = 0;
        else
            rf_phase = pi;
        end

        P = epg_rf(P, alpha, rf_phase);
        P = epg_grelax(P, T1, T2, TR/2, 0, 0, 0);

        
        M = epg_FZ2spins(P);
        S(k, 1) = M(1,1) + 1i*M(2,1);

        P = epg_grelax(P, T1, T2, TR/2, 0, 0, 0);

    end
    Iss = abs(S);
end