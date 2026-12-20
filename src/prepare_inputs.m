function [b,param,param_v1,kernel3,out,lgn,ex,random_state]=prepare_inputs(cfg)
%PREPARE_INPUTS Resolve the preset and generate the paper's trial inputs.
% param_v1 holds the effective (condition-specific) cortical parameters.
% ex is truncated to the V1 duration. lgn retains the full LGN realization.
root=fileparts(fileparts(mfilename('fullpath')));
validateattributes(cfg.duration_s,{'numeric'},{'scalar','finite','>=',0.4,'<=',10});
assert(abs(cfg.duration_s*10-round(cfg.duration_s*10))<1e-10, ...
    'OSNetwork:Duration','Legacy allocations require multiples of 0.1 s.');
assert(ismember(cfg.condition,{'bg','grating','onset'}));
assert(cfg.onset_s>=0 && cfg.onset_s<cfg.duration_s);
assert(cfg.analysis_start_s>=0 && cfg.analysis_start_s<cfg.duration_s);
assert(isequal(size(cfg.direction),[1 2]) && all(isfinite(cfg.direction)) && norm(cfg.direction)>0);
validateattributes(cfg.kernel_extra_delay_ms,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(cfg.lgn_seed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});

%% Fixed network and explicit run settings
b=load(fullfile(root,'data',cfg.data_file));
param=b.param;
param_v1=b.param_v1;
% The paper generates a full 7 s of LGN spikes even for shorter V1 trials.
% This affects the noise sequence for every subsequent LGN and V1 cell.
param.duration=max(param.duration,cfg.duration_s);
param_v1.duration=cfg.duration_s;
param_v1.onset=cfg.onset_s;
assert(param.dt==0.1 && param_v1.dt==0.1 && param.speed==0.004);
if strcmp(cfg.condition,'onset') && ~isempty(cfg.onset_f1_ei_scale)
    cfg.f1_ei_scale=cfg.onset_f1_ei_scale;
end
keys={'f1_ee_scale','f1_ei_scale','f2_equal_branch','lgn_gain_e_initial','lgn_gain_i_initial', ...
    'onset_gain_e_initial','onset_gain_i_initial'};
for k=1:numel(keys)
    validateattributes(cfg.(keys{k}),{'numeric'},{'scalar','positive','finite'});
    param_v1.(keys{k})=cfg.(keys{k});
end

%% Kernel and spatial profile (0.001 degree samples)
kernel3=b.kernel3;
kernel3.tker_off=[zeros(1,cfg.kernel_extra_delay_ms),kernel3.tker_off];
kernel3.tker_on=[zeros(1,cfg.kernel_extra_delay_ms),kernel3.tker_on];
dir=cfg.direction/norm(cfg.direction);
param.LGN_pos=pos_gen(b.grid,dir);
% LGN3's original tail construction has only been audited at this speed.
assert(round(max(param.LGN_pos(:,1))/param.speed)<param.duration*1000);
input=-sin(pi*((1:100000)/200+cfg.phase_pi));
if strcmp(cfg.condition,'bg')
    input=zeros(size(input));
elseif strcmp(cfg.condition,'grating')
    input=[zeros(1,1000),input]; % spatial samples at 0.001 degree each
end

%% LGN spikes and input to V1
rng(cfg.lgn_seed,'twister');
random_state.lgn_before=rng;
if strcmp(cfg.condition,'onset')
    [out,lgn]=lgnout(param,kernel3,input,cfg.onset_s);
    ex=ex_gen_onset_test(param_v1,b.Cat,b.Cat_i,b.LVwire,b.LVwire_i,lgn,cfg.onset_s);
else
    assert(cfg.onset_s==0,'Only onset trials accept a nonzero onset_s.');
    [out,lgn]=lgnout(param,kernel3,input);
    ex=ex_gen2(param_v1,b.Cat,b.Cat_i,b.LVwire,b.LVwire_i,lgn);
end
random_state.lgn_after=rng;
end
