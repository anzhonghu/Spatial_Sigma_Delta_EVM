function res = EVM_versus_SNR(varargin)
close all;
hwindow = waitbar(0,'Please wait...','Name','remaining time:');
par.savedata = 1;
par.runId = 1;
par.U = 1;
par.fc = 2.4e3;
par.S = 9;
par.BW = 21.6;
par.deltaf = par.BW / par.S;
par.L = 10;
par.P = par.L - 1;
par.N = 180;
par.OSR = par.N / par.S;
par.fs = par.N * par.deltaf;
par.B = 30;
par.f_FH = par.B * par.fs;
par.nosymbol = 10;
par.bps = 4;
par.phasedif = 2 * pi * 0.25;
par.theta0 = asin(0.3);
par.bigtheta = 2 / 180 * pi;
par.phi = par.phasedif * sin(par.theta0);
par.powerT = 20;%dBm
Noise_b = -94;%dBm
N0 = 10^(0.1*Noise_b);
par.powerTs = (10:5:40)';
par.Es = 10 .^ (0.1 * par.powerTs) / par.B;
par.ul = 0.3;%channel angle
par.sp = -1: 0.05: 1;
par.thetaul = asin(par.ul);
res.EVM = zeros(length(par.powerTs), 5);

%%%%%%%%%%%%%%%%
rng(par.runId);
par.symbols = [ -3-3i,-3-1i,-3+3i,-3+1i, ...
    -1-3i,-1-1i,-1+3i,-1+1i, ...
    +3-3i,+3-1i,+3+3i,+3+1i, ...
    +1-3i,+1-1i,+1+3i,+1+1i ];
par.symbols = par.symbols / sqrt(mean(abs(par.symbols).^2));
if par.S > 1 && mod(par.S, 2) == 0
    par.submap = [par.N-par.S/2+1:par.N, 2:ceil(par.S/2)+1];
elseif par.S > 1 && mod(par.S,2) == 1
    par.submap = [par.N-floor(par.S/2)+1:par.N, 1:floor(par.S/2)+1];
end
%%%%%%%%%%%%%%%
h_BS = 10;
switch(par.U)
    case 1
        dis_bu_hori = 30;
    case 4
        dis_bu_hori = [30,35,38,40];
    otherwise
        error('not supported yet')
end
dis_bu = sqrt(dis_bu_hori.^2 + h_BS^2);
pathlos_bu = 37.6 * log10(dis_bu) + 35.3;
pathlos_bu = 10 .^ (-pathlos_bu * 0.1 * 0.5);
received_signal_power = 10 * log10(sum(pathlos_bu.^2,2) * par.Es);
received_SNR = received_signal_power - Noise_b;
Signal_to_ed_ratios = (0:2:20)';
res.EVMd = zeros(length(par.powerTs), length(Signal_to_ed_ratios));
Hl_pl =  repmat(pathlos_bu, par.B, 1, par.L);
%%%%%%%%%%%%%%%%%
par.ave = 1e1;
par.Ntrial = 1e2;
hrandom = randn(par.L, par.U, par.ave) + 1i * randn(par.L, par.U, par.ave);
hthetarandom = rand(par.L, par.U, par.ave);
thetas = zeros(par.U, par.L);
% track simulation time
time_elapsed = 0; tic;
for iii = 1 : par.ave
    Hl = zeros(par.B, par.U, par.L);
    for u = 1 : par.U
        for l = 1 : par.L
            par.thetaulx = par.thetaul + par.bigtheta * (hthetarandom(l, u, iii) - 0.5);
            thetas(u, l) = par.thetaulx;
            zul = exp(1i * par.phasedif * sin(par.thetaulx));
            aul = zul.^(-(0 : par.B - 1));
            Hl(:, u, l) = aul.' * hrandom(l, u, iii) / sqrt(2 * par.L);
        end
    end
    Hl = Hl .* Hl_pl;
    Hf = fft(Hl, par.N, 3);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for n = 1 : length(par.powerTs)
        par.powerT = par.powerTs(n, 1);
        Es = 10 ^ (0.1 * par.powerT) / par.B;
        Rx = zeros(par.B, par.B, par.N);
        for m = 1 : par.N
            for k = 1 : par.S
                Rx(:, :, m) = Rx(:, :, m) + Es / par.N * Hf(:, :, par.submap(k)) * Hf(:, :, par.submap(k))' * exp(1i * 2 * pi * ((par.submap(k)-1) / par.N...
                    + par.fc / par.fs) * (m - 1));
            end
        end
        Ry1 = real(Rx);
        Ry1(:, :, 1) = Ry1(:, :, 1) + N0 / 2 * eye(par.B);
        D1 = diag(diag(Ry1(:, :, 1)));
        G1 = sqrt(2 / pi) * D1 ^ (-0.5);
        %% Ry
        Ry = Ry1;
        %% U矩阵
        U = zeros(par.B, par.B);
        for b = 1 : par.B
            U(b, b) = 1;
            for bb = 1 : b - 1
                U(b, bb) = exp(-1i * par.phi * (b - bb));%%%也就是相位角度phi设置成了一个固定值
            end
        end
        %% pai矩阵
        pai = zeros(par.B, par.B);
        for a = 1:par.B
            for b = 1:par.B
                if a >= b
                    pai(a, b) = (pi * 0.5 - 1).^(a-b);
                else
                    pai(a, b) = 0;
                end
            end
        end
        %% Rr[0],Re[0]
        Re = zeros(par.B, par.B, par.N);
        Rr = zeros(par.B, par.B, par.N);
        Rz = zeros(par.B, par.B, par.N);
        nn = 1;
        cc = 1-1/sqrt(2);
        Rr(1,1,nn) = Ry(1,1,nn);
        Re(1,1,nn) = (pi * 0.5 - 1) * Rr(1,1,nn);
        for b = 2:par.B
            bb = b;
            if 2==b
                Rr(b, bb, nn) = Ry(b, bb, nn) + Re(b-1, bb-1, nn);
            else
                Rr(b, bb, nn) = Ry(b, bb, nn) + 2 * cc * real(exp(-1i * par.phi) * Rr(b-1, bb, nn)) + Re(b-1, bb-1, nn);
            end
            Rr(bb, b, nn) = conj(Rr(b, bb, nn));
            Re(b, bb, nn) = (pi * 0.5 - 1) * Rr(b, bb, nn);
            Re(bb, b, nn) = conj(Re(b, bb, nn));
            if b < par.B
                bb=b+1;
                Rr(b, bb, nn) = Ry(b, bb, nn);
                Rr(bb, b, nn) = conj(Rr(b, bb, nn));
            end
        end
        D = diag(diag(Rr(:, :, 1)));
        G = 2/sqrt(pi) * D ^ (-0.5);
        G(1,1) = sqrt(2/pi) * D(1,1) ^ (-0.5);
        for b = 2:par.B
            if 2==b
                Rr(1,b,nn) = Ry(1,b,nn);
            else
                Rr(1,b,nn) = Ry(1,b,nn) + cc * exp(1i * par.phi) * Rr(1,b-1,nn);
            end
            g = D(1,1)^(-0.5) * Rr(1, b, nn) * D(b, b)^(-0.5);
            Rz(1,b,nn) = 2 / pi * asin(real(g)) * G(1,1)^(-1) * G(b,b)^(-1);
            Re(1,b,nn) = Rz(1,b,nn) - Rr(1,b,nn) + cc * Rr(1,b,nn) + exp(1i * par.phi) * Re(1,b-1,nn) + cc * Ry(1,b,nn);
            Rr(b, 1, nn) = conj(Rr(1, b, nn));
            Re(b,1,nn) = conj(Re(1,b,nn));
        end
        for b = 2:par.B
            for bb = b + 1 : par.B
                if bb>b+1
                    Rr(b, bb, nn) = Ry(b, bb, nn)  + cc * exp(1i * par.phi) * Rr(b, bb-1, nn);
                end
                g = D(b,b)^(-0.5) * Rr(b, bb, nn) * D(bb,bb)^(-0.5);
                Rz(b, bb, nn) = 4 / pi * (asin(real(g)) + 1i * asin(imag(g))) * G(b,b)^(-1) * G(bb,bb)^(-1);
                Re(b, bb, nn) = Rz(b, bb, nn) - Rr(b, bb, nn) + cc * Rr(b, bb, nn) * 2;
                Rr(bb, b, nn) = conj(Rr(b, bb, nn));
                Re(bb, b, nn) = conj(Re(b, bb, nn));
            end
        end
        %% Cet的计算及sigma_delta分析
        Cek = zeros(par.B, par.B, par.S);
        for kk = 1 : par.S
            for nn = 1 : par.N
                Cet = 2 * (U \ Re(:, :, nn) * inv(U)') * exp(-1i * 2 * pi * ((par.submap(kk)-1) / par.N + par.fc / par.fs) * (nn-1));
                Cek(:,:,kk) = Cek(:,:,kk) + Cet;
            end
        end
        for k = 1 : par.S
            Ak = ((Hf(:, :, par.submap(k)))' * (Hf(:, :, par.submap(k))))^(-1) * (Hf(:, :, par.submap(k)))';
            res.EVM(n, 1) = res.EVM(n, 1) + real(trace(Ak * (N0 * eye(par.B) + Cek(:, :, k)) * Ak'))...
                +real(norm(Ak * Hf(:, :, par.submap(k)) - eye(par.U),'fro')^2);
        end
        Cek1 = zeros(par.B, par.B, par.S);
        for kk = 1 : par.S
            for nn = 1 : par.N
                Cet = 2 * (Re(:, :, nn)) * exp(-1i * 2 * pi * ((par.submap(kk)-1) / par.N + par.fc / par.fs) * (nn-1));
                Cek1(:,:,kk) = Cek1(:,:,kk) + Cet;
            end
        end
        for u = 1 : par.U
            for k = 1 : par.S
                for l = 1 : par.L
                    tildebetau = 1 / (Hl_pl(1, u, 1));
                    x1 = trace(Cek1(:, :, k))-Cek1(par.B, par.B, k);
                    x2 = 4 * (sin(1/2*(par.phi-par.phasedif * sin(thetas(u, l)))))^2;
                    res.EVM(n, 2) = res.EVM(n, 2) + (x1*x2+Cek1(par.B, par.B, k)) * tildebetau^2/(par.B)^2/par.L;
                end
                res.EVM(n, 2) = res.EVM(n, 2) + N0/par.B*tildebetau^2;
            end
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        for tri = 1 : par.Ntrial
            b_uncoded = randi([0 1], par.U, par.bps * par.S*par.nosymbol); % data bits
            sk = zeros(par.U, par.N, par.nosymbol);
            for u = 1 : par.U
                idx = reshape(bi2de(reshape(b_uncoded(u,:), par.bps, [])', 'left-msb') + 1, par.S, []); % index
                sk(u, par.submap, :) = par.symbols(idx) * sqrt(Es);
            end
            sn = sqrt(par.N) * ifft(sk, par.N, 2);%公式(1)
            sn_cyc = reshape(cat(2, sn(:,end-par.P+1:end,:), sn), par.U, []);
            xnBB = zeros(par.B, length(sn_cyc) + par.L);
            for l = 1 : par.L
                xnBB(:, (1 : length(sn_cyc)) + l - 1) = xnBB(:, (1 : length(sn_cyc)) + l - 1) + Hl(:, :, l) * sn_cyc;
            end
            xnBB = xnBB(:, 1: length(sn_cyc));
            xnRF = sqrt(2)* real(xnBB .* repmat(exp(1i * 2 * pi * par.fc / par.fs * (0 : length(sn_cyc) - 1)), par.B, 1));%公式(6)
            wnBB = sqrt(1/2) * (randn(par.B, length(sn_cyc)) + 1i * randn(par.B, length(sn_cyc)));
            wnRF_unit = real(wnBB .* repmat(exp(1i * 2 * pi * par.fc / par.fs * (0 : length(sn_cyc) - 1)), par.B, 1));
            %% sigma_delta仿真
            wnRF = sqrt(N0) * wnRF_unit;
            ynRF = xnRF + wnRF;
            znRF = zeros(size(ynRF));
            r = zeros(size(ynRF));
            B = diag(G^(-1));
            znRF(1, :) = B(1, 1) * sign(ynRF(1, :));
            r(1, :) = ynRF(1, :);
            for m = 2 : par.B
                r(m, :) = ynRF(m, :) + exp(-1i * par.phi) * (r(m - 1, :) - znRF(m - 1, :));
                znRF(m, :) = B(m, 1) * (sign(real(r(m, :))) + 1i * sign(imag(r(m, :))));
            end
            znBB_cyc = sqrt(2) * znRF .*  repmat(exp(-1i * 2 * pi * par.fc / par.fs * (0 : length(znRF(1,:)) - 1)), par.B, 1);
            znBB_cyc = reshape(znBB_cyc, par.B, par.N + par.P, []);
            znBB = znBB_cyc(:, par.P + 1 : end, :);
            zkBB = sqrt(1/par.N) * fft(znBB, par.N, 2);
            skd = zeros(par.U, par.S, par.nosymbol);
            for k = 1 : par.S
                Ak = ((Hf(:, :, par.submap(k)))' * (Hf(:, :, par.submap(k))))^(-1) * (Hf(:, :, par.submap(k)))';
                skd(:, k, :) = Ak * squeeze(zkBB(:, par.submap(k), :));
            end
            res.EVM(n, 3) = res.EVM(n, 3) + sum(sum(sum(abs(skd - sk(:, par.submap, :)).^2))) / par.nosymbol;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %standard simulation
            znRF1 = G1 \ sign(ynRF);
            znBB_cyc = sqrt(2) * znRF1 .*  repmat(exp(-1i * 2 * pi * par.fc / par.fs * (0 : length(znRF1(1,:)) - 1)), par.B, 1);
            znBB_cyc = reshape(znBB_cyc, par.B, par.N + par.P, []);
            znBB = znBB_cyc(:, par.P + 1 : end, :);
            zkBB = sqrt(1 / par.N) * fft(znBB, par.N, 2);
            skd = zeros(par.U, par.S, par.nosymbol);
            for k = 1 : par.S
                Ak = ((Hf(:, :, par.submap(k)))' * (Hf(:, :, par.submap(k))))^(-1) * (Hf(:, :, par.submap(k)))';
                skd(:, k, :) = Ak * squeeze(zkBB(:, par.submap(k), :));
            end
            res.EVM(n, 4) = res.EVM(n, 4) + sum(sum(sum(abs(skd - sk(:, par.submap, :)).^2))) / par.nosymbol;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            ditherBB = sqrt(1/2) * (randn(par.B, length(sn_cyc)) + 1i * randn(par.B, length(sn_cyc)));
            ditherRF_unit = real(ditherBB .* repmat(exp(1i * 2 * pi * par.fc / par.fs * (0 : length(sn_cyc) - 1)), par.B, 1));
            for nn = 1 : length(Signal_to_ed_ratios)
                Signal_to_ed_ratio = Signal_to_ed_ratios(nn, 1);
                par.E_db = received_signal_power(n, 1) - Signal_to_ed_ratio;
                Ed = 10^(0.1*par.E_db);
                ditherRF = sqrt(Ed) * ditherRF_unit;
                Ry1(:, :, 1) = Ry1(:, :, 1) + N0 / 2 * eye(par.B);
                D2 = D1 + Ed / 2 * eye(par.B);
                G2 = sqrt(2 / pi) * D2 ^ (-0.5);
                znRF1 = G2 \ sign(ynRF + ditherRF);
                znBB_cyc = sqrt(2) * znRF1 .*  repmat(exp(-1i * 2 * pi * par.fc / par.fs * (0 : length(znRF1(1,:)) - 1)), par.B, 1);
                znBB_cyc = reshape(znBB_cyc, par.B, par.N + par.P, []);
                znBB = znBB_cyc(:, par.P + 1 : end, :);
                zkBB = sqrt(1 / par.N) * fft(znBB, par.N, 2);
                skd = zeros(par.U, par.S, par.nosymbol);
                for k = 1 : par.S
                    Ak = ((Hf(:, :, par.submap(k)))' * (Hf(:, :, par.submap(k))))^(-1) * (Hf(:, :, par.submap(k)))';
                    skd(:, k, :) = Ak * squeeze(zkBB(:, par.submap(k), :));
                end
                res.EVMd(n, nn) = res.EVMd(n, nn) + sum(sum(sum(abs(skd - sk(:, par.submap, :)).^2))) / par.nosymbol;
            end
        end
    end
    % Keep track of the simulation time
    if toc>10
        time=toc;
        time_elapsed = time_elapsed + time;
        % Update waitbar and message
        remain_time = time_elapsed*(par.ave/iii-1)/60;
        waitbar(iii/par.ave,hwindow,sprintf('%12.1f min',remain_time))
        tic
    end
end
close(hwindow)
for n = 1 : length(par.powerTs)
    res.EVM(n,5) = min(res.EVMd(n,:));
end

res.EVM(:,1) = sqrt(real(res.EVM(:,1)) ./ par.Es / (par.U * par.S * par.ave)) * 100;
res.EVM(:,2) = sqrt(real(res.EVM(:,2)) ./ par.Es / (par.U * par.S * par.ave)) * 100;
res.EVM(:,3) = sqrt(real(res.EVM(:,3)) ./ par.Es / (par.U * par.S * par.Ntrial * par.ave)) * 100;
res.EVM(:,4) = sqrt(real(res.EVM(:,4)) ./ par.Es / (par.U * par.S * par.Ntrial * par.ave)) * 100;
res.EVM(:,5) = sqrt(real(res.EVM(:,5)) ./ par.Es / (par.U * par.S * par.Ntrial * par.ave)) * 100;
res.datas = [par.powerTs res.EVM];

%%%%%%%%%%%%%%%%%%%%%%%%%%
figure
plot(par.powerTs, res.EVM(:, 1),'r-o')
hold on
plot(par.powerTs, res.EVM(:, 2),'r-s')
plot(par.powerTs, res.EVM(:, 3),'b-x')
plot(par.powerTs, res.EVM(:, 4),'b-s')
plot(par.powerTs, res.EVM(:, 5),'b-v')
legend('analysis-sigma','analysis-sigma2', 'sim-sigma','sim-standard','sim-standard-dither','Location', 'northeast')
xlabel('Transmisssion power [dBm]')
ylabel('EVM [%]')


end
