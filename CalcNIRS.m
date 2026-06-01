function [dHbR, dHbO, fig] = CalcNIRS(dataFile, SDS, tissueType, plotChannelIdx, extinctionCoefficientsFile, DPFperTissueFile, relDPFfile)
%% CalcNIRS - calculate and plot HbR and HbO concentration changes

% -------------------------
% Default inputs
% -------------------------
if nargin < 4 || isempty(plotChannelIdx)
    plotChannelIdx = [];
end

if nargin < 5 || isempty(extinctionCoefficientsFile)
    extinctionCoefficientsFile = 'ExtinctionCoefficientsData.csv';
end

if nargin < 6 || isempty(DPFperTissueFile)
    DPFperTissueFile = 'DPFperTissue.txt';
end

if nargin < 7 || isempty(relDPFfile)
    relDPFfile = 'RelativeDPFCoefficients.csv';
end

% -------------------------
% Input validation
% -------------------------
if ~ischar(dataFile) && ~isstring(dataFile)
    error('dataFile must be a file name.');
end

if ~isfile(dataFile)
    error('dataFile does not exist.');
end

if ~isnumeric(SDS) || SDS <= 0
    error('SDS must be a positive numeric value.');
end

if ~ischar(tissueType) && ~isstring(tissueType)
    error('tissueType must be a string.');
end

if ~isempty(plotChannelIdx)
    if ~isnumeric(plotChannelIdx) || any(plotChannelIdx < 1) || any(plotChannelIdx > 20)
        error('plotChannelIdx must contain channel numbers between 1 and 20.');
    end
end

if ~isfile(extinctionCoefficientsFile)
    error('Extinction coefficients file does not exist.');
end

if ~isfile(DPFperTissueFile)
    error('DPF per tissue file does not exist.');
end

if ~isfile(relDPFfile)
    error('Relative DPF file does not exist.');
end

% -------------------------
% Step 1: Load data
% -------------------------
data = load(dataFile);

if ~isfield(data, 'd')
    error('The data file must contain variable d.');
end

if ~isfield(data, 't')
    error('The data file must contain variable t.');
end

if isfield(data, 'DS')
    lambda = data.DS.Lambda;
elseif isfield(data, 'SD')
    lambda = data.SD.Lambda;
else
    error('The data file must contain DS.Lambda or SD.Lambda.');
end

d = data.d;
t = data.t;

if size(d,2) ~= 40
    error('The intensity matrix d must have 40 columns.');
end

I_lambda1 = d(:,1:20);
I_lambda2 = d(:,21:40);

% -------------------------
% Step 2: Calculate Optical Density
% -------------------------
I0_lambda1 = I_lambda1(1,:);
I0_lambda2 = I_lambda2(1,:);

OD_lambda1 = log10(bsxfun(@rdivide, I0_lambda1, I_lambda1));
OD_lambda2 = log10(bsxfun(@rdivide, I0_lambda2, I_lambda2));

% -------------------------
% Step 3: Load coefficients and DPF
% -------------------------
extTable = readtable(extinctionCoefficientsFile);

dpfTable = readtable(DPFperTissueFile, ...
    'FileType', 'text', ...
    'Delimiter', '\t');

relDPFTable = readtable(relDPFfile);

lambda1 = lambda(1);
lambda2 = lambda(2);

row_lambda1 = extTable.wavelength == lambda1;
row_lambda2 = extTable.wavelength == lambda2;

eps_HbO_lambda1 = extTable.HbO2(row_lambda1);
eps_HbR_lambda1 = extTable.HHb(row_lambda1);

eps_HbO_lambda2 = extTable.HbO2(row_lambda2);
eps_HbR_lambda2 = extTable.HHb(row_lambda2);

tissueRow = strcmp(dpfTable.Tissue, tissueType);

if ~any(tissueRow)
    error('The selected tissueType was not found in the DPF table.');
end

DPF_807 = dpfTable.DPF(tissueRow);

relRow_lambda1 = relDPFTable.wavelength == lambda1;
relRow_lambda2 = relDPFTable.wavelength == lambda2;

relDPF_lambda1 = relDPFTable.relDPFcoeff(relRow_lambda1);
relDPF_lambda2 = relDPFTable.relDPFcoeff(relRow_lambda2);

DPF_lambda1 = DPF_807 * relDPF_lambda1;
DPF_lambda2 = DPF_807 * relDPF_lambda2;

Leff_lambda1 = SDS * DPF_lambda1;
Leff_lambda2 = SDS * DPF_lambda2;

% -------------------------
% Step 4: Calculate dHbR and dHbO
% -------------------------
A = [eps_HbR_lambda1 * Leff_lambda1, eps_HbO_lambda1 * Leff_lambda1;
     eps_HbR_lambda2 * Leff_lambda2, eps_HbO_lambda2 * Leff_lambda2];

dHbR = zeros(size(OD_lambda1));
dHbO = zeros(size(OD_lambda1));

for ch = 1:20

    OD_ch = [OD_lambda1(:,ch), OD_lambda2(:,ch)];

    concentrations = (A \ OD_ch')';

    dHbR(:,ch) = concentrations(:,1);
    dHbO(:,ch) = concentrations(:,2);

end

% -------------------------
% Step 5: Plot selected channels
% -------------------------
fig = [];

if ~isempty(plotChannelIdx)

    fig = figure;

    for i = 1:length(plotChannelIdx)

        ch = plotChannelIdx(i);

        subplot(length(plotChannelIdx), 1, i);

        plot(t, dHbR(:,ch), 'b', 'LineWidth', 1.2);
        hold on;

        plot(t, dHbO(:,ch), 'r', 'LineWidth', 1.2);

        xlabel('Time [sec]');
        ylabel('Concentration Change');
        title(['Channel ', num2str(ch), ' - HbR and HbO Changes']);
        legend('\DeltaHbR', '\DeltaHbO');
        grid on;

    end
end

end