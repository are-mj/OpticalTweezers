function [TRIP,TZIP] = analyse_many(files,plotting,par)
% Anslyse list of files and concatenate results tables in TRIP and TZIP
% Input:
%   files: string array of file names.  
%          Either:  Full path and file name, starting with 'C:\'
%          or:      Short name, such that fullfile(datafolder,file) gives
%                   complete path and file
%   plotting:  1 - plot time series of force, with rips and zips
%              0 or absent:  Do not plot
% SEE ALSO:: collect_tables.m

if nargin < 3
  par = params;
end
if nargin < 2
  plotting = 0;
end
TRIP = [];
TZIP = [];
for i = 1:numel(files)
  % try
  [Trip,Tzip,data] = analyse_experiment(files(i),plotting,par);
  % catch ME
  %   rethrow(ME)
  %   continue  % Skip files that give error
  % end
  TRIP =[TRIP;Trip];
  TZIP = [TZIP;Tzip];
  fprintf('Rips: %4d, Zips: %4d Filename: %s  fileno %d\n',height(Trip),height(Tzip),files(i),i);
  if plotting
    drawnow;
  end
end
  