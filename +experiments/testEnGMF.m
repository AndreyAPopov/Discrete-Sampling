

nX = 40;
NXs = round(logspace(2, 4, 10));
NYs = [1 1e2 1e3];
MC = 1000;

timesdc  = zeros(numel(NXs), numel(NYs));
timesccf = zeros(numel(NXs), 1);
timesb   = zeros(numel(NXs), 1);

%% create prior
mu = zeros(nX, 1);
mu(floor(nX/2)) = -3.5;
P = diag(ones(nX, 1)) + diag(0.5*ones(nX - 1, 1), 1) +  + diag(0.5*ones(nX - 1, 1), -1);
sqP = sqrtm(P);

%% create measurement
nY = 1;
y = 1;
R = 1e-2;

h = @(x) vecnorm(x);
H = @(x) pagetranspose(reshape((x./vecnorm(x)), nX, 1, []));

%% warmup the execution
for i = 1:100
    NX = NXs(1);
    M = NX;
    w = rand(1, M);
    w = w/sum(w);
    W = cumsum(w);
    [~] = discreterandom.multinomial.divideandconquer(W, NX);
    [~] = discreterandom.multinomial.ccf(W, NX);
    [~] = discreterandom.multinomial.binary(W, NX);
end

for NXi = 1:numel(NXs)
    NX = NXs(NXi);
    timedc  = 0;
    timeccf = 0;
    timeb   = 0;

    for NYi = 1:numel(NYs)
        NY = NYs(NYi);

        for MCi = 1:MC
            muX = mu + sqP*randn(nX, NX);
            wX = ones(1, NX)/NX;

            A = sqrt(R)*randn(1, NY);
            Z = exprnd(1, 1, NY);
            A = sqrt(Z) .* A;
            muY = y + A;
            sbandY = ((4/(nY + 2))^(1/(nY + 4)))*((NY)^(-1/(nY + 4)));
            SigmaY = repmat((sbandY^2)*cov(muY.'), 1, 1, NY);
            wY = ones(1, NY)/NY;

            %% EnGMF with CCF
            sband = ((4/(nX + 2))^(1/(nX + 4)))*((NX)^(-1/(nX + 4)));
            SigmaX = repmat((sband^2)*cov(muX.'), 1, 1, NX);

            HmuX = H(muX);
            SigmaHmuXT = pagemtimes(SigmaX, 'none', HmuX, 'transpose');
            S = pagemtimes(HmuX, SigmaHmuXT) + reshape(SigmaY, nY, nY, 1, NY);

            d = reshape(h(muX) - reshape(muY, nY, 1, NY), nY, 1, NX, NY);
            s = pageeig(S);
            dSd = sum(d.*pagemldivide(S, d), 1);
            asXY = -0.5*dSd - 0.5*sum(log(s), 1) + reshape(log(wX), 1, 1, NX) + reshape(log(wY), 1, 1, 1, NY);

            asXY = reshape(asXY, 1, []);
            wXY = dlogsumexp(asXY, 2);
            WXY = cumsum(wXY);
            WXY = WXY/WXY(end);

            tic
            I = discreterandom.multinomial.ccf(WXY, NX);
            timeccf = timeccf + toc/MC;

            [IX, ~] = ind2sub([NX, NY], I);
            d = reshape(d, nY, 1, []);
            d = d(:, :, I);
            S = reshape(S, nY, nY, []);
            S = S(:, :, I);
            SigmaHmuXT = SigmaHmuXT(:, :, IX);
            muX = muX(:, IX);

            K = pagemrdivide(SigmaHmuXT, S);
            muXY = muX - reshape(pagemtimes(K, d), nX, NX);

            SigmaXY2 = SigmaX - pagemtimes(K, 'none', SigmaHmuXT, 'transpose');

            SigmaXY = (SigmaXY2 + pagetranspose(SigmaXY2))/2;

            [V, d] = pageeig(SigmaXY, 'vector');
            sqSigmaXY = pagetranspose(sqrt(d)).*V;

            muXpost = muXY + reshape(pagemtimes(sqSigmaXY, randn(nX, 1, NX)), nX, []);


        end
        for MCi = 1:MC
            muX = mu + sqP*randn(nX, NX);
            wX = ones(1, NX)/NX;

            A = sqrt(R)*randn(1, NY);
            Z = exprnd(1, 1, NY);
            A = sqrt(Z) .* A;
            muY = y + A;
            sbandY = ((4/(nY + 2))^(1/(nY + 4)))*((NY)^(-1/(nY + 4)));
            SigmaY = repmat((sbandY^2)*cov(muY.'), 1, 1, NY);
            wY = ones(1, NY)/NY;

            %% EnGMF with DaC
            sband = ((4/(nX + 2))^(1/(nX + 4)))*((NX)^(-1/(nX + 4)));
            SigmaX = repmat((sband^2)*cov(muX.'), 1, 1, NX);

            HmuX = H(muX);
            SigmaHmuXT = pagemtimes(SigmaX, 'none', HmuX, 'transpose');
            S = pagemtimes(HmuX, SigmaHmuXT) + reshape(SigmaY, nY, nY, 1, NY);

            d = reshape(h(muX) - reshape(muY, nY, 1, NY), nY, 1, NX, NY);
            s = pageeig(S);
            dSd = sum(d.*pagemldivide(S, d), 1);
            asXY = -0.5*dSd - 0.5*sum(log(s), 1) + reshape(log(wX), 1, 1, NX) + reshape(log(wY), 1, 1, 1, NY);

            asXY = reshape(asXY, 1, []);
            wXY = dlogsumexp(asXY, 2);
            WXY = cumsum(wXY);
            WXY = WXY/WXY(end);

            tic
            I = discreterandom.multinomial.divideandconquer(WXY, NX);
            timedc = timedc + toc/MC;

            [IX, ~] = ind2sub([NX, NY], I);
            d = reshape(d, nY, 1, []);
            d = d(:, :, I);
            S = reshape(S, nY, nY, []);
            S = S(:, :, I);
            SigmaHmuXT = SigmaHmuXT(:, :, IX);
            muX = muX(:, IX);

            K = pagemrdivide(SigmaHmuXT, S);
            muXY = muX - reshape(pagemtimes(K, d), nX, NX);

            SigmaXY2 = SigmaX - pagemtimes(K, 'none', SigmaHmuXT, 'transpose');

            SigmaXY = (SigmaXY2 + pagetranspose(SigmaXY2))/2;

            [V, d] = pageeig(SigmaXY, 'vector');
            sqSigmaXY = pagetranspose(sqrt(d)).*V;

            muXpost = muXY + reshape(pagemtimes(sqSigmaXY, randn(nX, 1, NX)), nX, []);

        end
        for MCi = 1:MC
            muX = mu + sqP*randn(nX, NX);
            wX = ones(1, NX)/NX;

            A = sqrt(R)*randn(1, NY);
            Z = exprnd(1, 1, NY);
            A = sqrt(Z) .* A;
            muY = y + A;
            sbandY = ((4/(nY + 2))^(1/(nY + 4)))*((NY)^(-1/(nY + 4)));
            SigmaY = repmat((sbandY^2)*cov(muY.'), 1, 1, NY);
            wY = ones(1, NY)/NY;

            %% EnGMF with Binary
            sband = ((4/(nX + 2))^(1/(nX + 4)))*((NX)^(-1/(nX + 4)));
            SigmaX = repmat((sband^2)*cov(muX.'), 1, 1, NX);

            HmuX = H(muX);
            SigmaHmuXT = pagemtimes(SigmaX, 'none', HmuX, 'transpose');
            S = pagemtimes(HmuX, SigmaHmuXT) + reshape(SigmaY, nY, nY, 1, NY);

            d = reshape(h(muX) - reshape(muY, nY, 1, NY), nY, 1, NX, NY);
            s = pageeig(S);
            dSd = sum(d.*pagemldivide(S, d), 1);
            asXY = -0.5*dSd - 0.5*sum(log(s), 1) + reshape(log(wX), 1, 1, NX) + reshape(log(wY), 1, 1, 1, NY);

            asXY = reshape(asXY, 1, []);
            wXY = dlogsumexp(asXY, 2);
            WXY = cumsum(wXY);
            WXY = WXY/WXY(end);

            tic
            I = discreterandom.multinomial.binary(WXY, NX);
            timeb = timeb + toc/MC;

            [IX, ~] = ind2sub([NX, NY], I);
            d = reshape(d, nY, 1, []);
            d = d(:, :, I);
            S = reshape(S, nY, nY, []);
            S = S(:, :, I);
            SigmaHmuXT = SigmaHmuXT(:, :, IX);
            muX = muX(:, IX);

            K = pagemrdivide(SigmaHmuXT, S);
            muXY = muX - reshape(pagemtimes(K, d), nX, NX);

            SigmaXY2 = SigmaX - pagemtimes(K, 'none', SigmaHmuXT, 'transpose');

            SigmaXY = (SigmaXY2 + pagetranspose(SigmaXY2))/2;

            [V, d] = pageeig(SigmaXY, 'vector');
            sqSigmaXY = pagetranspose(sqrt(d)).*V;

            muXpost = muXY + reshape(pagemtimes(sqSigmaXY, randn(nX, 1, NX)), nX, []);



        end

        timesdc(NXi, NYi)  = timedc;
        timesccf(NXi, NYi) = timeccf;
        timesb(NXi, NYi)   = timeb;
    end

    clf; tiledlayout(1,numel(NYs))
    for NYi = 1:numel(NYs)
        nexttile; hold on;
        plot(NXs, timesdc(:, NYi))
        plot(NXs, timesccf(:, NYi))
        plot(NXs, timesb(:, NYi))
    end
    drawnow;


end

save('testengmfresults.mat');


function as = dlogsumexp(as, dim)

if nargin < 2
    dim = 1;
end

m = max(as, [], dim);

as = exp(as - (m + log(sum(exp(as - m), dim))));

end