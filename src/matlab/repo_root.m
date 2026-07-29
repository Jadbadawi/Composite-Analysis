function root = repo_root()
%REPO_ROOT Absolute path to the root of this repository.
%   Paths are resolved from this file's own location rather than from the current
%   working directory, so the analysis scripts can be run from anywhere -- from the
%   MATLAB editor, from the repository root, or from src/matlab.
%
%   Example:
%       T = readtable(fullfile(repo_root(), 'data', 'abaqus-extracted', ...
%                              'outofplanedata2.xlsx'));

% This file lives at <root>/src/matlab/repo_root.m, so strip three levels.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
