function folder=run_simulation(cfg)
%RUN_SIMULATION Readable, serial MATLAB entry point; all seeds are explicit.
root=fileparts(fileparts(mfilename('fullpath')));
if ~isfield(cfg,'backend') || isempty(cfg.backend), cfg.backend = 'matlab'; end
assert(ismember(cfg.backend,{'matlab','cpp_native'}), ...
    'OSNetwork:Backend','cfg.backend must be ''matlab'' or ''cpp_native''.');
if isempty(cfg.v1_seed) && strcmp(cfg.backend,'cpp_native')
    cfg.v1_seed=cfg.lgn_seed;
end
if ~isempty(cfg.v1_seed)
    validateattributes(cfg.v1_seed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});
end
[b,param,param_v1,kernel3,out,lgn,ex,random_state]=prepare_inputs(cfg);

%% V1 simulation ('matlab' or optional 'cpp_native' accelerator)
if strcmp(cfg.backend,'cpp_native')
    random_state.v1_before=struct('Type','cpp_native_xoshiro256ss','Seed',uint64(cfg.v1_seed));
    timer=tic;
    res=V1_4_fast_cpp_native(param_v1,b.init_v1,ex,uint64(cfg.v1_seed));
    elapsed_s=toc(timer);
    random_state.v1_after=struct('Type','cpp_native_xoshiro256ss','Seed',uint64(cfg.v1_seed));
else
    if ~isempty(cfg.v1_seed), rng(cfg.v1_seed,'twister'); end
    random_state.v1_before=rng;
    timer=tic;
    res=V1_4_fast(param_v1,b.init_v1,ex);
    elapsed_s=toc(timer);
    random_state.v1_after=rng;
end
validate_result(res,param_v1);

%% Save to a fresh directory; retain the complete network spike trains
folder=tempname(fullfile(root,'outputs'));
mkdir(folder);
spike=res.spike(1:max(res.spike(1,:))+1,:);
roi_e=find(b.inde(1,:));
roi_i=size(b.Cat,1)+find(b.indi(1,:));
% Legacy trace rows are written at steps 10,20,...; the last allocated row is unused.
rows=1:round(cfg.duration_s*1000);
trace_time_s=rows/1000;
% L6 rows count proposed spikes in blocks starting at step 2,12,... .
l6_block_start_s=(rows-1)/1000+0.0002;
traces.VE=res.VE(rows,roi_e);
traces.VI=res.VI(rows,roi_i-size(b.Cat,1));
traces.HE=res.HE(rows,[roi_e roi_i]);
traces.HI=res.HI(rows,[roi_e roi_i]);
traces.L6=res.L6(rows,[roi_e roi_i]);
traces.ambient=res.amb(rows,roi_e);
traces.LGN=res.lgn(rows,roi_e);
clear res;
summary=spike_summary(spike,b.Cat,roi_e,roi_i,[cfg.analysis_start_s cfg.duration_s],cfg.preset);
meta.matlab_version=version;
meta.computer=computer;
meta.backend=cfg.backend;
meta.lgn_duration_s=param.duration;
meta.f1_scales=[param_v1.f1_ee_scale param_v1.f1_ei_scale];
meta.f2_equal_branch=param_v1.f2_equal_branch;
meta.elapsed_v1_seconds=elapsed_s;
meta.source_manifest=source_manifest(root);
if strcmp(cfg.backend,'cpp_native')
    meta.v1_rng='xoshiro256** + SplitMix64 + NumPy Ziggurat (C++)';
    meta.note='C++ native RNG backend; trajectories differ from MATLAB twister for the same seed.';
else
    meta.v1_rng='MATLAB twister';
    meta.note='Pure MATLAB run; no trial rejection and no latency offset.';
end
save(fullfile(folder,'result.mat'),'cfg','param','param_v1','kernel3','lgn','out', ...
    'random_state','spike','roi_e','roi_i','trace_time_s','l6_block_start_s','traces','summary','meta','-v7.3');
copyfile(fullfile(root,'src'),fullfile(folder,'src'));
copyfile(fullfile(root,'config'),fullfile(folder,'config'));
write_json(fullfile(folder,'run.json'),struct('config',cfg,'summary',summary,'meta',meta));
plot_run(spike,roi_e,roi_i,cfg,summary,fullfile(folder,'raster.png'));
fprintf('Saved %s | %s | %.1f s | V1 %.2f s\n%s\n', ...
    cfg.preset,cfg.condition,cfg.duration_s,elapsed_s,folder);
fprintf('ROI mean E %.6f Hz; I %.6f Hz over (%.3f, %.3f] s\n', ...
    summary.mean_hz(1),summary.mean_hz(end),summary.window_s);
end
