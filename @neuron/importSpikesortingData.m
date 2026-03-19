function allData=importSpikesortingData(excelFile)

% Get sheet names from the Excel file
[~, sheetNames] = xlsfinfo(excelFile);
% Define the columns you want to keep
% Exclude 'Valid Start' and 'Valid End'
selectedVars = {'Channel', 'Unit', 'Quality', 'Lead'};
% Initialize an empty table to store concatenated data
allData = table();
% Loop through each sheet
for i = 1:length(sheetNames)
    % Get the current sheet name
    currentSheet = sheetNames{i};
    % Read the entire sheet with variable names from first row
    sheetData = readtable(excelFile, ...
        'Sheet', currentSheet, ...
        'ReadVariableNames', true);
    
    % Keep only the columns we want
    existingVars = selectedVars(ismember(selectedVars, sheetData.Properties.VariableNames));
    % Keep only existing columns
    sheetData = sheetData(:, existingVars);
    
    % Convert to correct data types
    if any(ismember(existingVars,'Channel'))
        sheetData.Channel = string(sheetData.Channel);
    else
        sheetData.Channel(:) = "";
    end
    if any(ismember(existingVars,'Lead'))
        sheetData.Lead = string(sheetData.Lead);
    else
        sheetData.Lead(:) = "";
    end
    if any(ismember(existingVars,'Unit'))
        sheetData.Unit = double(sheetData.Unit);
    else
        sheetData.Unit(:) = NaN;
    end
    if any(ismember(existingVars,'Quality'))
        sheetData.Quality = double(sheetData.Quality);
    else
        sheetData.Quality(:) = NaN;
    end
    
    % Optionally add a column to track which sheet the data came from
    sheetData.SourceSheet = repmat(string(currentSheet), height(sheetData), 1);
    
    % Concatenate to the main table
    allData = [allData; sheetData];
    % Display progress
%     fprintf('Imported sheet %d of %d: %s\n', i, length(sheetNames), currentSheet);
end