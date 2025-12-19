%% difine default value of parameter

C = physconst('LightSpeed'); % 光速

% default システムパラメータ
K_USERS_MAIN = 6;   % num of users
N_GROUPS_MAIN = 2;  % num of groups

num_SIM_LAYERS = 7; % num of SIM layers
Me_X_META_ATOMS = 8;    % num of SIM element x axis
Me_Y_META_ATOMS = 8;    % num of SIm elemeent y axis
Me_META_ATOMS_PER_LAYER = Me_X_META_ATOMS * Me_Y_META_ATOMS;

TOTAL_POWER_PT_dBm = 20;    % transmission power
TOTAL_POWER_PT = 10^(TOTAL_POWER_PT_dBm / 10);
NOISE_POWER_dBm = -94;
NOISE_VARIANCE = 10^(NOISE_POWER_dBm / 10);

CARRIER_FREQ_GHz = 28;
CARRIER_FREQ = CARRIER_FREQ_GHz * 1e9;
LAMBDA_CARRIER = C / CARRIER_FREQ;

% SIM
META_ATOM_SPACING = LAMBDA_CARRIER / 2;     %meta atom element spacing
A_META_ATOM = META_ATOM_SPACING^2;          %area of meta atom
SIM_LAYER_SPACING_Z = LAMBDA_CARRIER / 4;     %sim layer spacing
BS_ANTENNA_SPACING = LAMBDA_CARRIER / 2;    %antenna spacing

%
RICIAN_K_FACTOR_dB = 13;
RICIAN_K_FACTOR = 10^(RICIAN_K_FACTOR_dB / 10);

Q_degree = 60;

% BS antenna
num_RF_Hrsma = 1 + N_GROUPS_MAIN + K_USERS_MAIN;
num_RF_rsma = 1 +  K_USERS_MAIN;

num_antenna_Hrsma = 1 + N_GROUPS_MAIN + K_USERS_MAIN;
num_antenna_rsma = 1 +  K_USERS_MAIN;


%% antenna position (fixed for this simulation)
antenna_height = 10;
BS_pos = [0,0,antenna_height];
SIM_pos = [SIM_LAYER_SPACING_Z,0,antenna_height];

normal_bs_array_plane = [1, 0, 0]; %アンテナの向き
normal_sim_layer_tx_surface = [1, 0, 0];

UE_MAX_RADIUS = 300;
UE_height = 1.5;

%% user distribution parameter
UE_DISTRIBUTION_TYPE = "clustered"; % "clustered" または "uniform"
NUM_UE_CLUSTERS = 2;
CLUSTER_CENTER_SPREAD_FACTOR = 1;
CLUSTER_RADIUS_FACTOR = 10;
cluster_centers = [30,300,150,200,100,50];

%% simulation system parameter

GROUP_PRECODER_MODE = "RZF-orth";            % "MF"/"RZF-orth"/"RZF-reg"
INCLUDE_GROUP_INTERF_IN_PRIVATE = true;      % Private分母に非所属グループ干渉を加算

mean_ite = 18*10;  %異なる設定の繰り返し回数
ite = 5;       %1試行の最適化の繰り返し回数

%%
MAX_ITERATIONS = 2000;
GROUP_UPDATE_INTERVAL = 1;
PHASE_OPTIMIZATION_ITERATIONS = 5;   % ← SPSAにより「各反復2評価」になるため少なめでOK
POWER_OPTIMIZATION_ITERATIONS = 1;   % ← 同上
GROUP_REFINEMENT_ITERATIONS = 1;
RZF_ALPHA_COEFF = 0.1;

%{
MAX_ITERATIONS = 1000;
GROUP_UPDATE_INTERVAL = 1;
PHASE_OPTIMIZATION_ITERATIONS = 5;   % ← SPSAにより「各反復2評価」になるため少なめでOK
POWER_OPTIMIZATION_ITERATIONS = 1;   % ← 同上
GROUP_REFINEMENT_ITERATIONS = 1;
RZF_ALPHA_COEFF = 0.1;
%}
%{
MAX_ITERATIONS = 2000;
GROUP_UPDATE_INTERVAL = 20;
PHASE_OPTIMIZATION_ITERATIONS = 10;   % ← SPSAにより「各反復2評価」になるため少なめでOK
POWER_OPTIMIZATION_ITERATIONS = 5;   % ← 同上
GROUP_REFINEMENT_ITERATIONS = 5;
RZF_ALPHA_COEFF = 0.1;
%}
%%

% パラメータを構造体にまとめる
params.INIT_LEARNING_RATE = 0.1;     % 旧: 勾配法用。SPSAでも未使用だが残置
params.FIN_DIFF_EPS = 1e-6;          % 旧: 有限差分。SPSAで未使用だが残置
params.L_SIM_LAYERS = num_SIM_LAYERS;
params.K_USERS_MAIN = K_USERS_MAIN;
params.Me_X_META_ATOMS = Me_X_META_ATOMS;
params.Me_Y_META_ATOMS = Me_Y_META_ATOMS;
params.Me_META_ATOMS_PER_LAYER = Me_META_ATOMS_PER_LAYER;
params.TOTAL_POWER_PT = TOTAL_POWER_PT;
params.NOISE_VARIANCE = NOISE_VARIANCE;
params.LAMBDA_CARRIER = LAMBDA_CARRIER;
params.A_META_ATOM = A_META_ATOM;
params.RICIAN_K_FACTOR = RICIAN_K_FACTOR;
params.BS_pos = BS_pos;
params.BS_ANTENNA_SPACING = BS_ANTENNA_SPACING;
params.SIM_pos = SIM_pos;
params.SIM_LAYER_SPACING_Z = SIM_LAYER_SPACING_Z;
params.META_ATOM_SPACING = META_ATOM_SPACING;
params.MAX_ITERATIONS = MAX_ITERATIONS;
params.GROUP_UPDATE_INTERVAL = GROUP_UPDATE_INTERVAL;
params.PHASE_OPTIMIZATION_ITERATIONS = PHASE_OPTIMIZATION_ITERATIONS;
params.POWER_OPTIMIZATION_ITERATIONS = POWER_OPTIMIZATION_ITERATIONS;
params.GROUP_REFINEMENT_ITERATIONS = GROUP_REFINEMENT_ITERATIONS;
params.RZF_ALPHA_COEFF = RZF_ALPHA_COEFF;
params.NUM_BS_ANTENNAS = K_USERS_MAIN + N_GROUPS_MAIN + 1;
params.GROUP_PRECODER_MODE = GROUP_PRECODER_MODE;
params.INCLUDE_GROUP_INTERF_IN_PRIVATE = INCLUDE_GROUP_INTERF_IN_PRIVATE;
params.Q_degree = Q_degree;
params.cluster_centers = cluster_centers;
params.CLUSTER_RADIUS_FACTOR = CLUSTER_RADIUS_FACTOR;
params.CLUSTER_CENTER_SPREAD_FACTOR = CLUSTER_CENTER_SPREAD_FACTOR;

params.num_RF_Hrsma = num_RF_Hrsma;
params.num_RF_rsma = num_RF_rsma;

params.num_antenna_Hrsma = num_antenna_Hrsma;
params.num_antenna_rsma = num_antenna_rsma;

params.NUM_UE_CLUSTERS = NUM_UE_CLUSTERS;
params.N_GROUPS_MAIN = N_GROUPS_MAIN;