function [Trip,Tzip,data,peakpos,valleypos] = analyse_fiber(fiber,plotting,par)
% If experiment records from a single protein (fiber) is saved into several 
% files, this functio will analyse all files for the same fiber in results 
% tables Trip and Tzip.
% Example:
%   [Trip,Tzip,data] = analyse_fiber('20230722/o')
%   will analyse '20230722/oA', '20230722/oB' etc

if nargin < 3
  par = params;
end
if nargin < 2
  plotting = 0;
end
d = dir(fullfile(datafolder,[char(fiber),'*.txt']));
files = strings(numel(d),1);
for i = 1:numel(d)
  files(i) = fullfile(d(i).folder,string(d(i).name));
end
files(contains(files,"COM"))=[];

[Trip,Tzip,data,peakpos,valleypos] = analyse_experiment(files(1),0,par);
if numel(files) >1
  for i = 2:numel(files)
    [Trip0,Tzip0,data0,peakpos0,valleypos0] = analyse_experiment(files(i),0,par);
    Trip = [Trip;Trip0];
    Tzip = [Tzip;Tzip0];
    data = [data;data0];
    nrows = size(data,1);
    peakpos = [peakpos;peakpos0+nrows];
    valleypos = [valleypos;valleypos0+nrows];  
  end
end

if plotting
  t = data(:,1);
  f = data(:,2);
  figure;
  plot(t,f);
  hold on;
  plot(Trip.Time,Trip.Force,'*r');
  plot(Tzip.Time,Tzip.Force,'ok','MarkerFaceColor','w')
  title(fiber);
  xlabel('Time (s)');
  ylabel('Force (pN)');
  hold off
end

