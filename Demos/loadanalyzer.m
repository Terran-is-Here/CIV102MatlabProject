clc, clear, clf, close all %clear code parameters as per usual
%% Documentation
% In terms of the bridge, assume it takes the following structure in terms
% of notation: 

% A=========================================B
% Where A is the left-most endpoint, and B is the right-most endpoint. 
% This analyzer solves from traversing a train from left TO right. 
% Then simply replicates a load traversing from right to left by flipping
% the data and then taking the envelope of that combined. 

% Assumptions
% Assumes that reactions (and train loads) are point loads. 

%% Simulation Parameters
simConfigs = struct; 
simConfigs.resolution = 1200;  %break bridge up into 1200 segments, resolution of 1mm per node 
L = 1200; %actual bridge length

n_train = 2*simConfigs.resolution; % train locations present, evenly split across span + bridge unloading 
dx = L/simConfigs.resolution; %Conversion ratio from real distance / nodes 

% Reallocating space for SFEs and BMEs. 
shearForceDiagrami = zeros(n_train,simConfigs.resolution+1);
bendingMomentDiagrami = zeros(n_train, simConfigs.resolution+1);

%% Train Loading Characteristics

% Distance of train loads (mm). Automatically scales based off resolution
trainLoadPositions = [-856 -680 -516	-340	-176	0]/dx; %right-most value is locomotive

% == Uniform Train Weight ==
% totalTrainWeight = 400; % in terms of Newtons
% cartWeights = ones(1,3).*totalTrainWeight/3; % Assume that the cartWeights is arranged in Cart 2, Cart 1, Locomotive. 
% trainLoads = ones(1,6).*totalTrainWeight/6*-1; %initial load is fully uniformly distributed

% Custom Weight Section
% Input train loads in terms of Cart 1, Cart 2, Locomotive. 
  [totalTrainWeight, trainLoads] =updateTrainLoads([135,135,182]);

%% Functions
% numerical integral
function out = NumericalIntegral(arr, dx)
    arguments
    arr double  %data array to "integrate" over
    dx double = 1 %scaling value 
    end
    out = zeros(1,size(arr,2));
    currentvalue = 0;
    for index = 1:size(arr,2)
        currentvalue  = currentvalue + arr(index)*dx; %scale by resolution if required 
        out(index) = currentvalue;
    end
end

function mask = TrimLoads(nodePositions, resolution) % Trims loads to not be effective if they are OFF the bridge
    arguments
        nodePositions double
        resolution double = 1200 
    end
    % If nodes are in [0,resolution] -> 1
    % else, not included (i.e. off the bridge) 
    mask = double((nodePositions >=0 ) & (nodePositions <= resolution));
end

% Take in a new set of cart weights, update axle loads and total train
% weight respectively. 
function [newTotalTrainWeight, newTrainLoads] =  updateTrainLoads(newCartWeights)
    newTotalTrainWeight = sum(newCartWeights,2); 
    newTrainLoads = zeros(1,6);
    newTrainLoads(1:2) = newCartWeights(1) / -2; % cart 2
    newTrainLoads(3:4) = newCartWeights(2) / -2; % cart 1
    newTrainLoads(5:6) = newCartWeights(3) / -2; % locomotive
end 

%% Load Simulation (Left to Right )
reactions = [0 0]; % Reaction at A, B respectively. 
for iteration = 1:n_train %step through each node, where iteration is the node at a point
    
    %distance from the left, scaled by resolution size 
    effectiveLoadLocations = (trainLoadPositions + iteration); % move train right by a node
    effectiveLoads = TrimLoads(effectiveLoadLocations,simConfigs.resolution).*trainLoads; %adds loads
    
    % Solving for reaction on far side: 
    reactions(2) = -1*sum(effectiveLoads.*effectiveLoadLocations)/(simConfigs.resolution); %considers resolution as distance basically
    reactions(1) = -1*sum(effectiveLoads) - reactions(2); 
    % solving for applied loads
    appliedLoads = zeros(1,simConfigs.resolution+1);
    appliedLoads(1) = reactions(1);
    appliedLoads(end) = reactions(2);
    
    for loadLocation = 1:6 % Iterate through each axle
        if effectiveLoadLocations(loadLocation) < 0 %if load location is negative, and thus off the track
            continue % pass this location as it's not needed
        end
        if effectiveLoadLocations(loadLocation) > simConfigs.resolution % if load location is off the bridge, do not include
            continue %pass this location as it's not needed. 
        end
        %step through all axle loads and put it on the beam
        loadPosition = round(effectiveLoadLocations(loadLocation))+1;
        appliedLoads(loadPosition) = appliedLoads(loadPosition)+ effectiveLoads(loadLocation);
    end 
    shearForceDiagrami(iteration,:) = NumericalIntegral(appliedLoads);
    
    %scale moment integral by scaling factor (as each step is equivalent to
    %L/resolution in terms of distance )
    bendingMomentDiagrami(iteration,:) = NumericalIntegral(shearForceDiagrami(iteration,:),dx); %scale by factor
end

%% Data Processing
% note that we only really care about the magnitude of the shear force
% present for our member, not the direction 
buffer1 = max(shearForceDiagrami,[],"ComparisonMethod","abs"); 
flippedMaxshearForceData = flip(buffer1); 
maxShearForceData = abs(max([buffer1;flippedMaxshearForceData],[],"ComparisonMethod","abs"));

% replicate and flip horizontally to find envelope for loading in the
% opposite direction
buffer2 = max(bendingMomentDiagrami,[],"ComparisonMethod","abs");
flippedMaxBendingMomentData = flip(buffer2)
maxBendingMomentdata = max([buffer2;flippedMaxBendingMomentData])

% plotting stuff
x_space = linspace(1,L,simConfigs.resolution+1);

%% SFE Diagram
figure(Name="SFE",NumberTitle="off") 
hold on

% plotting max value
[minY1, minX1] = max(maxShearForceData); %find max value
displayText1 = sprintf("(%g, %g)",minX1,minY1); %display text formatting 
plot(minX1,minY1, 'ro','MarkerSize',5) % plot point w/text formatting
text(minX1,minY1,displayText1,'VerticalAlignment','top','HorizontalAlignment','center')

plot(x_space,maxShearForceData, 'b') %plotting SFE
yline(0)
legend("Max Shear Force","Shear Force")
ylabel("Shear Force (N) (abs)")
xlabel("Distance along Beam (mm)")
title("Shear Force Envelope (abs) for "+ totalTrainWeight + "N")
hold off

%% BME Diagram
figure(Name="BME",NumberTitle="off") 
hold on
% plotting max value
[minY2, minX2] = max(maxBendingMomentdata); %find max value
displayText2 = sprintf("(%g, %g)",minX2,minY2);%display text formatting 
plot(minX2,minY2, 'ro','MarkerSize',5) % plot point w/text formatting
text(minX2,minY2,displayText2,'VerticalAlignment','top','HorizontalAlignment','center')

plot(x_space,maxBendingMomentdata, 'b') %plot BME
set(gca, 'YDir', 'reverse')
yline(0)
legend("Max Bending Moment","Bending Moment")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")
title("Bending Moment Envelope for " + totalTrainWeight + "N")
hold off

resolution = simConfigs.resolution; %purely for bridgeanalyzer's variable convention
save("bridgeloads.mat","maxShearForceData", "maxBendingMomentdata", "totalTrainWeight","resolution")