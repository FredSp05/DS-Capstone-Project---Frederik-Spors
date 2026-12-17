%% DS 190 Capstone: Intersubject correlation (ISC) analysis of biological motion
clear; close all; clc

projDir = '/Users/frederikspors/Desktop/DS Capstone Project';
addpath(genpath(fullfile(projDir, 'rca-master')))
locFile = fullfile(projDir, '128ChanPos.loc');

analyses = struct( ...
    'name',    {'Coherent vs Scrambled (250-600 ms)', ...
                'Emotional vs Neutral (250-600 ms)', ...
                'Emotional vs Neutral (1000-1600 ms)'}, ...
    'folder',  {'DataFiles', 'DataFiles_EmotVsNeut', 'DataFiles_EmotVsNeut_LateWin'}, ...
    'cond1',   {'Coherent',   'EmotionCoh', 'EmotionCoh'}, ...
    'cond2',   {'Scrambled',  'NeutralCoh', 'NeutralCoh'}, ...
    'label1',  {'Coherent',   'Emotional',  'Emotional'}, ...
    'label2',  {'Scrambled',  'Neutral',    'Neutral'}, ...
    'results', {'RCA_results.mat', 'RCA_results_EmotVsNeut.mat', 'RCA_results_EmotVsNeut_LateWin.mat'}, ...
    'rcaFig',  {'RCA_figure.png',  'RCA_figure_EmotVsNeut.png', 'RCA_figure_EmotVsNeut_LateWin.png'});


%% Part 1: Extract time windows from preprocessed EEG
runExtraction = false;

extractions = struct( ...
    'conds',   {{'Coherent', 'Scrambled'}, {'EmotionCoh', 'NeutralCoh'}, {'EmotionCoh', 'NeutralCoh'}}, ...
    'timeWin', {[.250 .600], [.250 .600], [1.000 1.600]}, ...
    'outDir',  {'DataFiles', 'DataFiles_EmotVsNeut', 'DataFiles_EmotVsNeut_LateWin'});

if runExtraction
    SetUpAnalysisDirsActObserve;
    GroupSubjectInfoActObserve_PREP;
    SubjectList_AO = SubjectList;
    SubjectFilepath_AO = append(RootDir_AO, SubjectList_AO);

    clear SubjectList
    SetUpAnalysisDirsActObserve_AO1AE2;
    GroupSubjectInfoActObserve_AO1AE2_PREP;
    SubjectList_AO1AE2 = SubjectList;
    SubjectFilepath_AO1AE2 = append(RootDir_AO, SubjectList_AO1AE2);

    SubjectList = cat(1, SubjectFilepath_AO, SubjectFilepath_AO1AE2);
    NumSubjects = length(SubjectList);
    ExpLabels = {'ActObs', 'AO1AE2'};

    for e = 1:numel(extractions)
        Conds   = extractions(e).conds;
        timeWin = extractions(e).timeWin;
        outDir  = fullfile(projDir, extractions(e).outDir);

        for s = 1:NumSubjects
            [PathID, SubjectID] = strtok(SubjectList{s}, 'S');
            SubjectDir = [PathID SubjectID filesep];
            ExpCode = contains(PathID, 'AO1AE2');
            for c = 1:numel(Conds)
                InFile  = [SubjectDir SubjectID '_' Conds{c} '_PREP_EpRej.set'];
                OutFile = fullfile(outDir, [SubjectID '_' ExpLabels{ExpCode+1} '_RCA_' Conds{c} '.mat']);
                INEEG = pop_loadset(InFile);
                EEG   = pop_select(INEEG, 'time', timeWin);
                data  = permute(EEG.data, [2 1 3]);
                save(OutFile, 'data', '-mat');
                clear data EEG INEEG
            end
        end
    end
end


%% Part 2: Reliable components analysis (RCA)
runRCA = true;

if runRCA
for a = 1:numel(analyses)
    cd(fullfile(projDir, analyses(a).folder))
    d1 = dir(['*' analyses(a).cond1 '*.mat']);
    nSubj = length(d1);

    BigData = cell(2, nSubj);
    for s = 1:nSubj
        load(d1(s).name, 'data');
        BigData{1, s} = data;
        load(strrep(d1(s).name, analyses(a).cond1, analyses(a).cond2), 'data');
        BigData{2, s} = data;
    end

    close all
    [dataOut, W, A] = rcaRun(BigData, [], 3, [], [], 1, locFile);
    clear BigData

    subjects = {d1.name}';
    save(fullfile(projDir, analyses(a).results), 'dataOut', 'W', 'A', 'subjects')
    saveas(gcf, fullfile(projDir, analyses(a).rcaFig))
end
end
cd(projDir)


%% Part 3: Leave-one-out ISC
isc = cell(1, numel(analyses));
for a = 1:numel(analyses)
    S = load(fullfile(projDir, analyses(a).results), 'dataOut');
    isc{a} = computeISC(S.dataOut);
end


%% Part 4: Wilcoxon signed-rank tests (Table 1)
for a = 1:numel(analyses)
    fprintf('\n%s\n', analyses(a).name);
    fprintf('%-4s %16s %16s %8s %8s %7s %8s %6s\n', 'RC', ...
        ['Mean(SD) ' analyses(a).label1], ['Mean(SD) ' analyses(a).label2], ...
        'Median1', 'Median2', 'z', 'p', 'r');
    for k = 1:3
        x1 = isc{a}(:, k, 1);
        x2 = isc{a}(:, k, 2);
        [p, ~, stats] = signrank(x1, x2);
        r = stats.zval / sqrt(numel(x1));
        fprintf('RC%d  %7.3f (%.3f)  %7.3f (%.3f) %8.3f %8.3f %7.2f %8.4f %6.2f\n', ...
            k, mean(x1), std(x1), mean(x2), std(x2), median(x1), median(x2), ...
            stats.zval, p, r);
    end
end

%% Part 5: Bar graphs of mean ISC (Figures 2, 4 and 6)
barSpecs = struct( ...
    'colors', {[0.20 0.40 0.70; 0.85 0.50 0.20], ...
               [0.70 0.20 0.30; 0.55 0.55 0.55], ...
               [0.70 0.20 0.30; 0.55 0.55 0.55]}, ...
    'title',  {'Coherent vs Scrambled PLDs', 'Emotional vs Neutral PLDs', ...
               'Emotional vs Neutral PLDs (late window)'}, ...
    'ylim',   {[0 0.8], [0 0.8], [-0.1 0.8]}, ...
    'file',   {'BarGraph_CohVsScr.png', 'BarGraph_EmoVsNeu.png', 'BarGraph_EmoVsNeu_LateWin.png'});

for a = 1:numel(analyses)
    nP = size(isc{a}, 1);
    heights = squeeze(mean(isc{a}, 1));
    errors  = squeeze(std(isc{a}, 0, 1)) / sqrt(nP);

    figure('Color', 'w', 'Position', [100 100 600 450])
    b = bar(heights);
    b(1).FaceColor = barSpecs(a).colors(1, :);
    b(2).FaceColor = barSpecs(a).colors(2, :);
    hold on
    for c = 1:2
        errorbar(b(c).XEndPoints, heights(:, c), errors(:, c), 'k', ...
            'LineStyle', 'none', 'LineWidth', 1.2)
    end
    if barSpecs(a).ylim(1) < 0
        yline(0, 'k')
    end
    for k = 1:3
        p = signrank(isc{a}(:, k, 1), isc{a}(:, k, 2));
        if p < .001
            text(k, max(heights(k, :) + errors(k, :)) + 0.05, '***', ...
                'HorizontalAlignment', 'center', 'FontSize', 14)
        end
    end
    hold off
    set(gca, 'XTickLabel', {'RC1', 'RC2', 'RC3'}, 'FontSize', 12)
    ylabel('Mean ISC')
    ylim(barSpecs(a).ylim)
    legend(b, {analyses(a).label1, analyses(a).label2}, 'Location', 'northeast')
    title(barSpecs(a).title)
    box off
    saveas(gcf, fullfile(projDir, barSpecs(a).file))
end

function isc = computeISC(dataOut)
[nCond, nPeople] = size(dataOut);
nComp = size(dataOut{1, 1}, 2);
isc = zeros(nPeople, nComp, nCond);
for cond = 1:nCond
    for comp = 1:nComp
        responses = zeros(size(dataOut{cond, 1}, 1), nPeople);
        for person = 1:nPeople
            responses(:, person) = mean(dataOut{cond, person}(:, comp, :), 3);
        end
        for person = 1:nPeople
            others = responses;
            others(:, person) = [];
            isc(person, comp, cond) = corr(responses(:, person), mean(others, 2));
        end
    end
end
end
