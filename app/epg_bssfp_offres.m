function [SI, pha] = epg_bssfp_offres(FAs, T1, T2, TR, df)
    
    nFreqs = length(df);
    SI  = zeros(nFreqs, 1);
    pha = zeros(nFreqs, 1);

    nRF  = length(FAs);
    nPRE = 200;

    nTot = nRF + nPRE;

    for i = 1:nFreqs
        i_df = df(i);

        phi0 = 2 * pi * i_df * (TR/2);
        twist = [exp(1i*phi0); exp(-1i*phi0); 1];

        P = zeros(3, 2*nRF);
        P(3,1) = 1;

        % apply alpha/2 RF pulse
        PreAlpha = FAs(1)/2;
        P = epg_rf(P, PreAlpha, pi);

        % Relax + Twist (TR/2)
        P = epg_grelax(P, T1, T2, TR/2, 0, 0, 0);
        P = bsxfun(@times, P, twist); % apply off-resonance twist

        % main loop
        for k = 1:nTot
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
            P = bsxfun(@times, P, twist);
            
            % acquisition (only last step)
            if k == nTot
                M = epg_FZ2spins(P);
                SI(i) = abs(M(1,1) + 1i*M(2,1));
                pha(i) = angle(M(1,1) + 1i*M(2,1));
            end

            P = epg_grelax(P, T1, T2, TR/2, 0, 0, 0);
            P = bsxfun(@times, P, twist);
        end
    end
end


