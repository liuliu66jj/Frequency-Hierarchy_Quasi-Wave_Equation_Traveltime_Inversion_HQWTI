%%% Acoustic wave equation traveltime inversion
% 1. Data preparation:
%   (1) ground truth model & observation system --→ observed data
%   (2) initial model & same observation system --→ calculated data
% 2. Connective Function → findpeaks

%  Copyright (C) 2026 Center, All rights reserved.
%  author:  Wu Qiyu
%  last update:  Jan 21, 2026
%  purpose:  Quasi-wave equation traveltime inversion (QWTI) [2DTDFD, acoustic]

clc;
%% Step 0: use Model.m first & Load Basic Info.
fn = "105m_400hz_R13-44m.sgy";
[~,SegyHeader] = ReadSegyFast(fn);
time = SegyHeader.time;  dt_real = time(1);
T_real = SegyHeader.ns;

clearvars -except  dt_real dPML dg Lz Lx vp_ini rho_ini first_arl
[num_rc, num_s] = size(first_arl);
first_arl_min = floor(min(first_arl,[],"all")/time(1));
first_arl_max = ceil(max(first_arl,[],"all")/time(1));

%% Acoustic Wave Equation
% Calculation accuracy
ord = 4;

% Time
T = 3e3;
dt = dt_real/2;  % (s)

% Stability Condition
vp_max = max(vp_ini(:));
if dt/dg*vp_max > 0.75
    error(['System of equations is NOT stable: ',num2str(dt/dg*vp_max),' > ',num2str(0.75)]);
else
    fprintf(['System of equations is stable: ',num2str(dt/dg*vp_max),' < ',num2str(0.75), '\n']);
end

% Ricker Wavelet
ts = -1.2e-3:dt:1.2e-3;
fs = 1100;            % Peak freq.
A = 10;               % Amplitude
Fs = 1/dt;  N = dt*T*Fs;  freq_axis = (0:N-1)*Fs/N;
wave = zeros(1,T);
wave(1:length(ts)) = A*(1-2*(pi*fs*ts).^2).*exp(-(pi*fs*ts).^2);  % Ricker wavelet
wave(length(ts)+1:end) = 0;
[~,ts1] = max(wave);

% Sources and Receivers
l_s(1:num_s,1) = dPML+1:2/dg:dPML+2/dg*num_s;  l_s(1:num_s,2) = dPML+1;
l_rc(1:num_rc,1) = dPML+1:2/dg:dPML+2/dg*num_rc;  l_rc(1:num_rc,2) = Lx-dPML;

%% Iterative process
iter_total = 10;
breakcond1 = 0; breakcond2 = 0;

% Open CPUs
np = parpool("Processes",8);
disp([num2str(np.NumWorkers),' CPUs are using now!']);

%% Core
for iter = 1:iter_total
    disp(['Iter = ',num2str(iter)]);
    tic;

    % new forward calculation
    if iter == 1
        first_arl_move = round(first_arl/dt) + ts1;
        quasi_wffa = zeros(T,num_rc,num_s);    % Quasi-waveform of specific seismic phase
        for is = 1:num_s
            for ir = 1:num_rc
                quasi_wffa(first_arl_move(ir,is)-(ts1-2):end,ir,is) = -wave(1:T-(first_arl_move(ir,is)-(ts1-2))+1)/A;  % ———— revise every time
            end
        end
        vp_k = vp_ini;
    end
    
    t1 = tic;
    parfor is = 1:num_s
        [rm_stx(:,:,is),~,~,...
            ptf(:,:,:,is),pbf(:,:,:,is),plf(:,:,:,is),prf(:,:,:,is),...
            vxf(:,:,is),vzf(:,:,is),pf(:,:,is)] = ...
            FDM_2D_Acous_TT_bs(dg,Lx,Lz,dt,T,ord,dPML,vp_k,rho_ini,wave,l_s,is,l_rc);
    end
    fprintf(['Forward consume ' num2str(toc(t1)) 's.\n'])
    
    % Find Calculated Arrival Times
    MPH = 1e-1;
    while true
        for is = 1:num_s
            for ir = 1:num_rc
                [~, temp1] = findpeaks(-rm_stx(:,ir,is)/max(abs(rm_stx(:,ir,is))),...
                    'MinPeakHeight',1e-3);
                rm_st_at_locs(ir,is,iter) = temp1(1);
            end
        end
        % manual validation
        user_ans = input('Arrival Times correct or not? Y/N: ','s');
        if strcmpi(user_ans, 'y')
            disp(['Iter ' num2str(iter) ' continue ...'])
            break
        elseif strcmpi(user_ans, 'n')
            MPH = input('Min Peak Height: ');
        else
            disp('Invalid input，only Y/N.');
            return
        end
    end
    cc_oc_l_movet = rm_st_at_locs(:,:,iter)*dt-first_arl_move*dt;  % imagesc(cc_oc_l_movet); colorbar()
    [Tm_max,~] = max(ceil(abs(cc_oc_l_movet)/dt+1),[],"all");

    % Loss function
    lf = 0.5*cc_oc_l_movet.^2;
    lf_sum(iter) = sum(lf(:));
    fprintf('Loss of current velocity model (No. %d): %5f \n', iter-1, sum(lf(:)));

    % Back propagation for iterative process
    % gradient calculation
    % 1. back-propagated wavelet
    Ex = zeros(num_rc,num_s);
    dtwx = zeros(T,num_rc,num_s);
    for is = 1:num_s
        for ir = 1:num_rc
            % observed data
            po_temp = quasi_wffa(:,ir,is);
            po_tm = zeros(T+2*Tm_max,1);
            tmt = cc_oc_l_movet(ir,is); tm = round(tmt/dt);
            po_tm(Tm_max+tm:Tm_max+tm+T-1,1) = po_temp;
            po_tm_new = po_tm(Tm_max+1:Tm_max+T);
            po_tm_new_der = [diff(po_tm_new)/dt; 0];
            po_tm_new_der2 = [0; diff(po_tm_new_der)/dt];
            po_tm_new_der2 = smoothdata(po_tm_new_der2,'gaussian',50);
            % calculated data
            pcx_new_der = [diff(rm_stx(1:end,ir,is))/dt; 0];
            pcx_new_der = smoothdata(pcx_new_der,'gaussian',200);
            Ex(ir,is) = sum(po_tm_new_der.*pcx_new_der);
            dtwx(:,ir,is) = -2/Ex(ir,is)*po_tm_new_der2*tmt;
        end
    end
    % 2. cross-correlation
    grad = zeros(Lz,Lx,num_s); il_com_s = zeros(Lz,Lx,num_s); t1 = tic;
    parfor is = 1:num_s
        grad(:,:,is) = FDM_2D_Acous_grad_wp(dg,Lx,Lz,dt,T,ord,dPML,...
            vp_k,rho_ini,ts1,is,l_rc,dtwx,ptf,pbf,plf,prf,vxf,vzf,pf);
    end
    fprintf(['Inversion consume ' num2str(toc(t1)) 's.\n'])
    grad_all = sum(-grad,3);
    grad_all(:,Lx-dPML) = grad_all(:,Lx-dPML-1);
    for i = 1:Lz
        for j = 1:Lx
            if i<=dPML || i>Lz-dPML || j<=dPML || j>Lx-dPML
                grad_all(i,j) = 0;
            end
        end
    end
    % 3. adjust γ(x)
    gama_f_pos = 1; gama_f_neg = -1; imgs = 3;
    SL_f = 10;
    while true
        gama_temp = 1./vp_k.^3.*grad_all;
        gama_ave = mean(abs(gama_temp(dPML+1:end-dPML,dPML+1:end-dPML)),'all');
        gama_UPlim = gama_ave*gama_f_pos;
        gama_LOWlim = gama_ave*gama_f_neg;
        gama_temp(gama_temp > gama_UPlim) = gama_UPlim;
        gama_temp(gama_temp < gama_LOWlim) = gama_LOWlim;
        gama(:,:,iter) = gama_temp;
        als(:,iter) = max(vp_k(:))/max(abs(gama(:,:,iter)),[],'all')/SL_f;
        % visualization
        temp1 = gama(:,:,iter).*als(:,iter);
        figure(2)
        subplot(311); imagesc(temp1(dPML+1:end-dPML,dPML+1:end-dPML)); colorbar(); daspect([1 1 1])
        subplot(312); imagesc(vp_k(dPML+1:end-dPML,dPML+1:end-dPML)+temp1(dPML+1:end-dPML,dPML+1:end-dPML)); colorbar(); daspect([1 1 1])
        subplot(313); imagesc(imgaussfilt(vp_k(dPML+1:end-dPML,dPML+1:end-dPML)+temp1(dPML+1:end-dPML,dPML+1:end-dPML),imgs)); colorbar(); daspect([1 1 1])
        % manual validation
        user_ans = input('Any abnormal points? Y/N: ','s');
        if strcmpi(user_ans, 'y')
            disp(['Iter ' num2str(iter) ': try to check gradient!'])
            user_ans = input('Revise gama, step_length (SL) or imgs: ','s');
            if strcmpi(user_ans, 'gama')
                gama_f_pos = input('Gradient upper limit (default=1): ');
                gama_f_neg = input('Gradient lower limit (default=-1): ');
            elseif strcmpi(user_ans, 'SL')
                SL_f = input('Divide step Length by (default=10): ');
            elseif strcmpi(user_ans, 'imgs')
                imgs = input('Guassian filter(default=3): ');
            else
                disp('Invalid input, end the program.');
                return
            end
        elseif strcmpi(user_ans, 'n')
            % Velocity model update
            vp_k = vp_k + temp1;
            vp_k_fil = imgaussfilt(vp_k,imgs);
            vp_k_all(:,:,iter) = vp_k;
            vp_k_fil_all(:,:,iter) = vp_k_fil;
            vp_k = vp_k_fil;
            disp(['Iter ' num2str(iter) ' finish!'])
            break
        else
            disp('??? END')
            return
        end
    end

    figure(); imagesc(vp_k); colorbar()
    hold on;
    plot([dPML+1 Lx-dPML], [Lz-dPML Lz-dPML], 'b'); plot([dPML+1 dPML+1], [dPML+1 Lz-dPML], 'b');
    plot([Lx-dPML Lx-dPML], [dPML+1 Lz-dPML], 'b'); plot([dPML+1 Lx-dPML], [dPML+1 dPML+1], 'b');
    scatter(l_rc(:,2), l_rc(:,1), '^k');
    scatter(l_s(:,2), l_s(:,1), '*r');
    hold off
    xlabel ('X  (m)'); ylabel('Depth  (m)')
    xticks(dPML+1:40:Lx-dPML); xticklabels(0:40*dg:(Lx-2*dPML)*dg)
    yticks(dPML+1:40:Lz-dPML); yticklabels(13:40*dg:(Lz-2*dPML)*dg+13)


    % Finish loop
    if iter >= 2
        % type 1
        if lf_sum(iter-1)-lf_sum(iter) <= 1e-4 &&  lf_sum(iter-1)-lf_sum(iter) >= 0
            breakcond1 = breakcond1 + 1;
        end
        % type 2
        if lf_sum(iter-1)-lf_sum(iter) < 0
            breakcond2 = breakcond2 + 1;
        end
    end
    if breakcond1 == 10
        figure(2); plot(lf_sum)
        fprintf('Convergence. \n');
        break
    end
    if breakcond2 == 3
        figure(2); plot(lf_sum)
        fprintf('Gradient is hard to converge. \n');
        break
    end

    if sum(vp_k < 0, "all") > 0
        figure(2); plot(lf_sum)
        fprintf('Some velocities < 0! \n');
        break
    end

    toc;
end

% Close CPUs
delete(gcp('nocreate'))