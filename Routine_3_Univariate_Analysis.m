% Routine developed for the article submitted to the journal Metabolomics
% GC-MS profiling of the polar urinary metabolome identifies candidate biomarkers associated with endometriosis
% Supervisor: Prof. Dr. Murilo de Oliveira Souza
% PhD Student: Tayná de Oliveira Costa

% ------------------------------------------------------------------------
% UNIVARIATE ANALYSIS
% ------------------------------------------------------------------------

% ------------------------------------------------------------------------
% IMPORT TUPA MATRIX
% ------------------------------------------------------------------------
T_final = readtable('Loess_corrected_bio.xlsx', ...
    'Sheet', 'Loess_Bio_Final');

feature_names = T_final{:,1};
SamplesName = T_final.Properties.VariableNames(2:end);
SamplesName = cellstr(SamplesName);
X_final = double(T_final{:,2:end})';
nSamples = numel(SamplesName);
y_final = nan(nSamples,1);

for i = 1:nSamples
    if startsWith(SamplesName{i}, 'P', 'IgnoreCase', true)
        y_final(i) = 1;
    elseif startsWith(SamplesName{i}, 'N', 'IgnoreCase', true)
        y_final(i) = 2;
    else
        error('Amostra sem classificação P ou N: %s', SamplesName{i});
    end
end

% ------------------------------------------------------------------------
%  DEFINE GROUPS
% ------------------------------------------------------------------------

% P = Endometriosis
% N = Controls

idxP = startsWith(SamplesName, 'P');
idxN = startsWith(SamplesName, 'N');

fprintf('Endometriosis (P): %d\n', sum(idxP));
fprintf('Controls (N):      %d\n\n', sum(idxN));

% Check expected sample numbers
if sum(idxP) ~= 39
    warning('Expected 39 endometriosis samples, but found %d.', sum(idxP));
end

if sum(idxN) ~= 23
    warning('Expected 23 control samples, but found %d.', sum(idxN));
end

% ------------------------------------------------------------------------
%  INITIALIZE RESULTS
% ------------------------------------------------------------------------

nFeatures = size(X_final,2);

meanP   = nan(nFeatures,1);
meanN   = nan(nFeatures,1);

medianP = nan(nFeatures,1);
medianN = nan(nFeatures,1);

FC      = nan(nFeatures,1);
log2FC  = nan(nFeatures,1);

pValue  = nan(nFeatures,1);

AUC     = nan(nFeatures,1);

% ------------------------------------------------------------------------
% UNIVARIATE ANALYSIS + ROC/AUC
% ------------------------------------------------------------------------

for i = 1:nFeatures

    % ---------------------------------------------------------------
    % Values for each group
    % ---------------------------------------------------------------

    valuesP = X_final(idxP,i);
    valuesN = X_final(idxN,i);

    % Remove NaN and Inf
    valuesP = valuesP(isfinite(valuesP));
    valuesN = valuesN(isfinite(valuesN));


    % ---------------------------------------------------------------
    % Descriptive statistics
    % ---------------------------------------------------------------

    if ~isempty(valuesP)

        meanP(i)   = mean(valuesP);
        medianP(i) = median(valuesP);

    end

    if ~isempty(valuesN)

        meanN(i)   = mean(valuesN);
        medianN(i) = median(valuesN);

    end


    % ---------------------------------------------------------------
    % Fold Change
    %
    % FC = Mean Endometriosis / Mean Control
    %
    % FC > 1  = higher in endometriosis
    % FC < 1  = higher in controls
    % ---------------------------------------------------------------

    if meanN(i) > 0 && meanP(i) > 0

        FC(i) = meanP(i) / meanN(i);

        log2FC(i) = log2(FC(i));

    end


    % ---------------------------------------------------------------
    % Mann-Whitney U test
    % ---------------------------------------------------------------

    if numel(valuesP) >= 2 && numel(valuesN) >= 2

        pValue(i) = ranksum(valuesP, valuesN);

    end


    % ---------------------------------------------------------------
    % ROC / AUC
    %
    % Endometriosis = 1
    % Controls      = 0
    %
    % AUC is converted to a direction-independent value:
    % AUC_final = max(AUC, 1-AUC)
    % ---------------------------------------------------------------

    if numel(valuesP) >= 2 && numel(valuesN) >= 2

        X_ROC = [valuesP(:); valuesN(:)];

        Y_ROC = [ ...
            ones(numel(valuesP),1); ...
            zeros(numel(valuesN),1)];

        % Remove any remaining invalid values
        validROC = isfinite(X_ROC) & isfinite(Y_ROC);

        X_ROC = X_ROC(validROC);
        Y_ROC = Y_ROC(validROC);

        % ROC curve
        [~,~,~,auc_raw] = perfcurve( ...
            Y_ROC, ...
            X_ROC, ...
            1);

        % Direction-independent AUC
        AUC(i) = max(auc_raw, 1 - auc_raw);

    end

end

% ------------------------------------------------------------------------
% BENJAMINI-HOCHBERG FDR CORRECTION
% ------------------------------------------------------------------------

% FDR calculated across all tested features

valid = ~isnan(pValue);

p_valid = pValue(valid);

% Sort p-values
[p_sorted, sortIdx] = sort(p_valid);

% Number of valid tests
m = length(p_sorted);

% Benjamini-Hochberg adjustment
adj_sorted = p_sorted .* m ./ (1:m)';

% Enforce monotonicity
for i = m-1:-1:1

    adj_sorted(i) = min( ...
        adj_sorted(i), ...
        adj_sorted(i+1));

end

% Adjusted p-values cannot exceed 1
adj_sorted(adj_sorted > 1) = 1;

% Return to original feature order
adj_valid = nan(m,1);

adj_valid(sortIdx) = adj_sorted;

% Complete FDR vector
FDR = nan(nFeatures,1);

FDR(valid) = adj_valid;

% ------------------------------------------------------------------------
% DEFINE SIGNIFICANCE AND DIRECTION
% ------------------------------------------------------------------------

Significant = FDR < 0.05;

Direction = strings(nFeatures,1);

Direction(log2FC > 0) = "Higher in endometriosis";
Direction(log2FC < 0) = "Higher in controls";
Direction(log2FC == 0) = "No change";

% ------------------------------------------------------------------------
%  CREATE RESULTS TABLE
% ------------------------------------------------------------------------

Results_Univariate = table( ...
    feature_names, ...
    meanP, ...
    meanN, ...
    medianP, ...
    medianN, ...
    FC, ...
    log2FC, ...
    pValue, ...
    FDR, ...
    AUC, ...
    Significant, ...
    Direction, ...
    'VariableNames', { ...
    'Metabolite', ...
    'Mean_Endometriosis', ...
    'Mean_Control', ...
    'Median_Endometriosis', ...
    'Median_Control', ...
    'FC_P_over_N', ...
    'log2FC', ...
    'p_value', ...
    'FDR', ...
    'AUC', ...
    'Significant_FDR_005', ...
    'Direction'});

% ------------------------------------------------------------------------
% FEATURES WITH p < 0.05
% ------------------------------------------------------------------------
p005_features = Results_Univariate( ...
    Results_Univariate.p_value < 0.05, :);

p005_features = sortrows(p005_features, 'p_value', 'ascend');

fprintf('\n');
fprintf('========================================\n');
fprintf('FEATURES WITH RAW p < 0.05\n');
fprintf('========================================\n');

fprintf('Number of features: %d\n\n', height(p005_features));

disp(p005_features(:, { ...
    'Metabolite', ...
    'FC_P_over_N', ...
    'log2FC', ...
    'p_value', ...
    'FDR', ...
    'AUC', ...
    'Direction'}));
