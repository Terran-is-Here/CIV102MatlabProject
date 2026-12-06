clc, clear, clf
close all
%% About 
% The term "Node" corresponds to a specific section of the bridge being simulated. 

% The term "resolution" corresponds to how many "nodes" of the bridge we
% create from the length passed as a parameter.

%% Data Import
%loads data corresponding to max shear, max bending, and total train weight experienced
load("bridgeloads.mat") 

%% Simulation Settings
simConfigs = struct; %setup as structured array
simConfigs.L = 1200;  %bridge analysis span
simConfigs.resolution = resolution;  %share same resolution as datafile
simConfigs.dx = simConfigs.L/simConfigs.resolution; %scaling factor for resolution / distance

%% Material Property Fields
materialProperties = struct(...
    "maxTensileStress",30,... %MPa
    "maxCompressiveStress",6, ... %MPa
    "maxShearStress",4, ... %MPa
    "elasticModulus",4000, ... %MPa
    "poissonRatio",0.2, ... %ratio as per usual
    "glueStrength", 2, ...% MPa
    "thickness", 1.27);  %mm

%% Bridge Geometry Functions

% Wrapper function which provides an array of Structs pertaining to the
% interacting thickness of a glue object, and the 
% depth in the structure that it is present in (use the depth of max Q) 
function gluePropertyObject = constructGlueObject(glueThickness, glueDepth)
    gluePropertyObject = struct("glueThickness", glueThickness, "glueDepth", glueDepth); 
end 

% Wrapper function which provides named fields for objects.
% Height and width are per usual, initial Y value should be measured from
% the top.
function bridgeGeometryObject = constructBridgeGeometryObject(width, height, initialYValue,initialHorizontalPosition)
arguments
    width (1,1) double
    height (1,1) double
    initialYValue (1,1) double
    initialHorizontalPosition (1,1) double = 0 %used for display
end  
    bridgeGeometryObject = struct( ...
        "width",width, ... % height of members
        "height",height, ... % height of members
        "initialYValue",initialYValue, ... % distance from the top
        "initialHorizontalPosition", initialHorizontalPosition); %initial horizontal position, carried from geometry visualizer
end

% Calculates I, centroid, and appends section height and deck thickness 
% for a given cross-section and returns it's values. 
function arr = BridgeNodeConstructor(bridgeGeometry,bridgeGlueGeometry,L,deckThickness,configs,case1Width,closedBottomFlag,endFlag)  
    arguments
        bridgeGeometry  % array corresponding to the corresponding cross-sectional geometry objects present
        bridgeGlueGeometry % array corresponding to the location of glue and their corresponding behavior
        L  % length of the corresponding node container to create
        deckThickness % how thick the bridge deck is (used for other calcs) 
        configs  %configuration settings from simulation
        case1Width  % width of flange for case1 calculations 
        closedBottomFlag = false %If this section has a closed bottom (used to differentiate between fail cases) 
        endFlag = false  % If this section is the end of the bridge (increment value by one) 
    end
    
    % first, calculate corresponding centroidal depth 
    totalArea = 0; numerator = 0; 
    for number = 1:length(bridgeGeometry)
        geometricObject = bridgeGeometry(number); % per geometric object
        objectArea = geometricObject.width * geometricObject.height; %find area
        totalArea = totalArea + objectArea; % increment total area 
    
        % A*(y_bar local + y_actual) 
        numerator = numerator + objectArea*(geometricObject.height*0.5 + geometricObject.initialYValue);
    end 
    nodeCentroid = numerator/totalArea; %calculate node centroid 
    
    % calculate corresponding moment of inertia 
    nodeMomentOfInertia = 0; 
    for number = 1:length(bridgeGeometry)
        geometricObject = bridgeGeometry(number);
        objectArea = geometricObject.width * geometricObject.height; % find area
        objectCentroidHeight = geometricObject.height*0.5 + geometricObject.initialYValue; %assuming rectangles 

        nodeMomentOfInertia = nodeMomentOfInertia ...
            + (geometricObject.width*(geometricObject.height^3))/12; % iterate static (bh^3)/12
        
        nodeMomentOfInertia = nodeMomentOfInertia...
            + objectArea*((objectCentroidHeight - nodeCentroid)^2); %calculate AD^2
    end 

    % find section height 
    sectionHeight = max([bridgeGeometry.height] + [bridgeGeometry.initialYValue]);

    % return array of structs
    effectiveNodeLength = round(configs.resolution * (L / configs.L)) + endFlag;
    arr = repmat(struct( ...
        "nodeMomentOfInertia",nodeMomentOfInertia, ... % Return corresponding term of I for the node
        "nodeCentroid",nodeCentroid, ... % Return corresponding term of ybar of the node from the top
        "sectionHeight",sectionHeight,... % Return corresponding height of the section overall
        "bridgeGeometryObjects", bridgeGeometry,... % Return corresponding objects that went into constructing this object. 
        "bridgeGlueGeometry", bridgeGlueGeometry, ... % Return applicable glue geometry at some certain point. 
        "deckThickness", deckThickness, ... % Return deck thickness (used for some other analysis) 
        "closedBottom", closedBottomFlag, ... % Return if section has a closed bottom or not (used for case 3 analysis modes) 
        "case1Width", case1Width)...  % Return case width
        ,effectiveNodeLength,1); % scale by sim scaling factor
end

% Defaults to traversing downwards, indicate negative direction to traverse upwards. 
function Q = findQEffective(depth,centroidalAxis,geometryObjects, direction)
    % FINDQEFFECTIVE finds the effective First Moment of Area, Q for some set of geometric objects, at some 
    % depth, and in a certain direction from a shear-free surface
    arguments
        depth (1,1) double
        centroidalAxis (1,1) double
        geometryObjects struct
        direction (1,1) double = 1 
        
    end

    % Concept: At the depth, find the values where our object's end less than that value. I.e. find where v_start is less than our thing. 
    effectiveObjects = geometryObjects([]); % 
    for i  = 1:numel(geometryObjects)%iterate through all Geometric Objects
        geometricObject = geometryObjects(i);
        % case in which direction is positive 
        
        if (geometricObject.initialYValue < depth) & direction == 1 % if our object starts higher up than our depth, then adjust accordingly
            effectiveObjects(end+1) = geometricObject; % not preallocating but geometry should be simple anyways
        elseif (geometricObject.initialYValue+geometricObject.height) > depth & direction == -1 % if our object starts lower than our depth, then adjust accordingly
            effectiveObjects(end+1) = geometricObject; % not preallocating but geometry should be simple anyways
        end
    end

    % compute effective height and centroidal distance 
    Q = 0;
    for i = 1:numel(effectiveObjects)
        effectiveObject = effectiveObjects(i);
        objectBottom = effectiveObject.height + effectiveObject.initialYValue;
        
        % needs to be fixed for more complex geometries
        if direction == 1
            if (objectBottom > depth)
                effectiveHeight = depth-effectiveObject.initialYValue;
            else
                effectiveHeight = effectiveObject.height; 
            end
            effectiveCentroidDistance = abs(effectiveHeight*0.5 + effectiveObject.initialYValue-centroidalAxis);
        elseif direction == -1
            if (effectiveObject.initialYValue < depth) 
                effectiveHeight = objectBottom - depth ;
                effectiveCentroidDistance = abs(depth + effectiveHeight*0.5 - centroidalAxis);
            else
                effectiveHeight = effectiveObject.height;
                effectiveCentroidDistance = abs(effectiveObject.initialYValue + effectiveObject.height*0.5 - centroidalAxis); 
            end
        end
        effectiveArea = effectiveHeight * effectiveObject.width;  %find effective area
        Q = Q + effectiveArea*effectiveCentroidDistance; %AD
    end 
end 

% Solves for the max shear force given a member's maximum shear stress. 
function V = findMaxShearForce(tauMax,I,B,Q)
    V = (tauMax*I*B)/Q;
end 

% Solves for the shear stress experienced by an object with an applied
% shear force V. Requires geometric parameters V,Q,I,B as per usual. 
function tau = findShearStress(V,Q,I,B)
    tau = (V*Q)/(I*B);
end

% Wrapper function which finds the maximum value of a moment pertaining to local
% buckling (cases 1 to 3). Assumes that Flexural stress is the only source
% of potential axial stress. 
function M = findLocalBucklingMax(materialProperties,momentOfInertia,k,depth,thickness,width)
    % Returns max safe value of M that can be supplied. 
    arguments
        materialProperties;
        momentOfInertia;
        k;
        depth;
        thickness;
        width;
    end
        ratio = thickness/width; %t/b
        % Calculate maximum moment possible by setting sigma to be flexural
        % stress. uses equation from class for plate buckling :) 
        M = ((k*(pi^2)*materialProperties.elasticModulus*momentOfInertia)/(12*depth*(1-materialProperties.poissonRatio^2)))*ratio^2;
end

function width = findWidthAtDepth(depth, bridgeGeometry)
% Finds the effective width at some depth in terms of the bridge geometry
% (used for shear force calculations)
    arguments
        depth
        bridgeGeometry
    end

    width = 0; 
    for geometryObjectNumber = 1:length(bridgeGeometry) %iterate through geometry and find values 
        geometryObject = bridgeGeometry(geometryObjectNumber); % fetch geometry object
        if (depth >= geometryObject.initialYValue) && (depth <= geometryObject.height)
            width = width + geometryObject.width; 
        end
    end 
end 

%% Bridge Geometry Construction
% Define the corresponding bridge geometry here. 
% Note that from the way this code was written, the first member ALWAYS
% CORRESPONDS to the free vertical beam used for Case 2 (3?) analysis in
% Local Buckling. 

bridgeProperties = struct; 
bridgeProperties.webWidth = 80; % Width between main webs, used for Shear Analysis 

% Standard Glue Depths 
% Glue Thickness, Glue Depth
mainDeckGlueProperties = constructGlueObject([10 10 10.27], [1.27 1.27*2 1.27*3]);

bridgeDesign3_Spine = [
    % Used for actual geometry  calculations
    constructBridgeGeometryObject(1.27,97.46-2.54*1.5,1.27+1.27*2,82.5-1.27) %web tall right
    constructBridgeGeometryObject(17.5,0,0,0) %purely for overhangs
    % Main Deck Objects
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(100,1.27,1.27,0) %main deck / span
    constructBridgeGeometryObject(65,1.27,1.27+1.27,0) %main deck / span
    %Spine Flat
    constructBridgeGeometryObject(22.3*2,1.27,1.27*3,27.77)
    %spine vertical
    constructBridgeGeometryObject(1.27,15,1.27+1.27*2+1.27,50-1.27)% vertical part
    constructBridgeGeometryObject(1.27,15,1.27+1.27*2+1.27,50)% vertical part
    % Glue Tabs 
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,18.77)
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,72.13)
    % web 
    constructBridgeGeometryObject(1.27,97.46-2.54*1.5,1.27+1.27*2,17.5) %web tall left
    % bottom
    constructBridgeGeometryObject(65,1.27,98.73,17.5)      
    ];

bridgeDesign3_SpineLess = [
    % Used for actual geometry  calculations
    constructBridgeGeometryObject(1.27,97.46-2.54*1.5,1.27+1.27*2,82.5-1.27) %web tall right
    constructBridgeGeometryObject(17.5,0,0,0) %purely for overhangs
    % Main Deck Objects
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(100,1.27,1.27,0) %main deck / span
    constructBridgeGeometryObject(65,1.27,1.27+1.27,0) %main deck / span
    %Spine Flat
    constructBridgeGeometryObject(22.3*2,1.27,1.27*3,27.77)
    % Glue Tabs 
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,18.77)
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,72.13)
    % web 
    constructBridgeGeometryObject(1.27,97.46-2.54*1.5,1.27+1.27*2,17.5) %web tall left
    % bottom
    constructBridgeGeometryObject(65,1.27,98.73,17.5)      
    ];

bridgeSection1 = BridgeNodeConstructor(bridgeDesign3_Spine,mainDeckGlueProperties,540,1.27*4,simConfigs, 65*0.5,true,false); % spine midspan
bridgeSection2 = BridgeNodeConstructor(bridgeDesign3_SpineLess,mainDeckGlueProperties,330,1.27*4,simConfigs, 65,true,true); % spineless, end section
bridgeSection3 = BridgeNodeConstructor(bridgeDesign3_SpineLess,mainDeckGlueProperties,330,1.27*4,simConfigs, 65,true,false); % spineless, end section

bridgeNodeContainer = [bridgeSection3; bridgeSection1; bridgeSection2];

% Bridge Diaphragm Locations
bridgeDiaphragmLocations = round(linspace(1,simConfigs.resolution+1, 8)); %assume evenly spaced

% input mm from left 
%bridgeDiaphragmLocations = [1 12 204 201 520 195 291 2490]./dx %for unevenly spaced
%% Failure Mode Analysis
for nodeNumber = 1:length(bridgeNodeContainer) %For every node within the bridge..
    
    % For each pixel, get properties of that pixel
    % "Individual Bridge Node"
    IBN= bridgeNodeContainer(nodeNumber);
    
    % Finding Flexural Stress.
    % Since Y-Axis is measured from the top being 0: 
    if maxBendingMomentdata(nodeNumber) > 0 % Check for if top is in tens/comp, positive -> top in comp. 
        bridgeNodeContainer(nodeNumber).maxCompressiveBendingMoment = ...   
        (materialProperties.maxCompressiveStress*IBN.nodeMomentOfInertia)...
        /IBN.nodeCentroid;

        bridgeNodeContainer(nodeNumber).maxTensileBendingMoment = ...   
            (materialProperties.maxTensileStress*IBN.nodeMomentOfInertia)...
            /(IBN.sectionHeight-IBN.nodeCentroid);
    
    elseif maxBendingMomentdata(nodeNumber) < 0 %reversed sign
        bridgeNodeContainer(nodeNumber).maxTensileBendingMoment = ...   
        (materialProperties.maxCompressiveStress*IBN.nodeMomentOfInertia)...
        /IBN.nodeCentroid;

        bridgeNodeContainer(nodeNumber).maxCompressiveBendingMoment = ...   
            (materialProperties.maxTensileStress*IBN.nodeMomentOfInertia)...
            /(IBN.sectionHeight-IBN.nodeCentroid);
    end % does not account for moment = 0, analysis is irrelevant in these locations. 

    
    % Finding the Max Shear Stress experienced for a certain member 
    % Finding Q
    topQ = findQEffective(IBN.nodeCentroid,IBN.nodeCentroid,IBN.bridgeGeometryObjects,1);
    nodeMaxShearStress = findShearStress(maxShearForceData(nodeNumber),topQ,IBN.nodeMomentOfInertia,IBN.bridgeGeometryObjects(1).width*2);
    bridgeNodeContainer(nodeNumber).nodeMaxShearStress = nodeMaxShearStress;
    
    
    % Checking for Glue Failure at Depth
    % Bridge Glue Geometry Object Index
    bridgeNodeContainer(nodeNumber).maxGlueShearForce = []; %buffer
    for bridgeGGOIndex = 1:length(IBN.bridgeGlueGeometry.glueThickness) % assume lists are equal length
        glueDepth = IBN.bridgeGlueGeometry.glueDepth(bridgeGGOIndex);
        glueThickness = IBN.bridgeGlueGeometry.glueThickness(bridgeGGOIndex);
        QEffective = findQEffective(glueDepth, IBN.nodeCentroid, IBN.bridgeGeometryObjects); % Find effective Q at this height 

        bridgeNodeContainer(nodeNumber).maxGlueShearForce(end+1,1) =  findMaxShearForce(materialProperties.glueStrength,IBN.nodeMomentOfInertia, glueThickness,QEffective);
    end

    % Checking for Wall Shear Failure 
    wallQ = findQEffective(IBN.nodeCentroid,IBN.nodeCentroid,IBN.bridgeGeometryObjects,1);
    centroidalThickness = findWidthAtDepth(IBN.nodeCentroid, IBN.bridgeGeometryObjects); 
    bridgeNodeContainer(nodeNumber).maxWallShearForce = ...
    findMaxShearForce(materialProperties.maxShearStress,IBN.nodeMomentOfInertia,centroidalThickness,wallQ); % now dynamically adjusted!

    % Checking for MainSpan - Failure Mode 1 from local buckling (Flexural) 
    
    bridgeNodeContainer(nodeNumber).maxTopLocalMoment = ...
        findLocalBucklingMax(materialProperties,IBN.nodeMomentOfInertia,4,IBN.nodeCentroid,IBN.deckThickness,IBN.case1Width); % base on midspacing span
    
    
    % Checking for MainSpan - Failure Mode 2 (edges) from local buckling (Flexural) 
    
    webEdgeWidth = IBN.bridgeGeometryObjects(2); 
    bridgeNodeContainer(nodeNumber).maxTopEdgeLocalMoment = ...
        findLocalBucklingMax(materialProperties,IBN.nodeMomentOfInertia,0.425,IBN.nodeCentroid,IBN.deckThickness,webEdgeWidth.width); % adjust with edges
    
    % Checking for Web Member - Failure Mode 3 (Webs) from Shear 
    
    % first, find vertical unanchored web member, assume geometric object 1 represents this member. 
    case3TestObject = IBN.bridgeGeometryObjects(1); 
    % find corresponding effective height
    effectiveHeight = IBN.nodeCentroid-case3TestObject.initialYValue; %assume that object is inherently clipped (of course) 
    if IBN.closedBottom % if closed bottom is present
    bridgeNodeContainer(nodeNumber).maxCase3Moment = ...
        findLocalBucklingMax(materialProperties,IBN.nodeMomentOfInertia,6,effectiveHeight,1.27,effectiveHeight); 
    else
       % bridgeNodeContainer(nodeNumber).maxCase3Moment = ...
          %  findLocalBucklingMax(materialProperties,IBN.nodeMomentOfInertia,3.2125,effectiveHeight,1.27,effectiveHeight); % Set it equal to 3.2125? 
        bridgeNodeContainer(nodeNumber).maxCase3Moment = ...
            findLocalBucklingMax(materialProperties,IBN.nodeMomentOfInertia,0.425,effectiveHeight,1.27,effectiveHeight); % based off actual case 2 
    end
end 

% Shear Thin Plate Buckling 
% Iterate for every region..
% Shear Thin Plate Buckling Constant
sTPBC = ((5*(pi^2)*materialProperties.elasticModulus)/(12*(1-materialProperties.poissonRatio^2)));

for region = 2:length(bridgeDiaphragmLocations)
    regionStart = bridgeDiaphragmLocations(region-1);
    regionEnd = bridgeDiaphragmLocations(region);
    

    for nodeIndex = regionStart:regionEnd  %update corresponding fail values per node

        IBN = bridgeNodeContainer(nodeIndex); 
        verticalComponent = IBN.bridgeGeometryObjects(1);
        ratio1 = verticalComponent.width/verticalComponent.height; 
        ratio2 = verticalComponent.width/((regionEnd-regionStart)*simConfigs.dx);
        maxShearStress = sTPBC*(ratio1^2 + ratio2^2); 
        bridgeNodeContainer(nodeIndex).maxShearThinPlateBuckleStress = maxShearStress;
    end 
end

%% Factor of Safety Calculations 
% Each node now has it's corresponding maximum values, as such we can
% compare their factor of safety by simply checking each node's max value. 
% Note that for Factor of Safety, we also want to return what failure mode
% is the minimum. 

% For the failure mode array, we will let it be a matrix to allow for
% faster indexing. Recall that we analyzed our nodes in the following
% order: 
% maxCompressiveMoment, maxTensileMoment, maxShearStress,
% maxGlueStress(s), Wall Shear Failure, MidSpan Failure (Case 1), Edge
% Failure (Case 2), Web Member Shear Failure (3), Failure Mode (4) 
% In other words, each will be a 9x1 array containing all these values. 
for nodeNumber = 1:length(bridgeNodeContainer)
    IBN = bridgeNodeContainer(nodeNumber); % Get each individualNode 
    maxShearForce = abs(maxShearForceData(nodeNumber)); 
    maxBendingMoment = maxBendingMomentdata(nodeNumber); 

        % For glue failure, we simply take the minimum. I don't know how to
        % pass this through just yet. 
    glueStressSFS = NaN(1,length(IBN.maxGlueShearForce)); % preallo
    for glueStressNumber = 1:length(IBN.maxGlueShearForce)
        glueStressSFS(glueStressNumber) =  IBN.maxGlueShearForce(glueStressNumber)/maxShearForce;
    end 

    safetyFactorArray = [
    IBN.maxCompressiveBendingMoment/maxBendingMoment; % Max Bending moment w/ compression
    IBN.maxTensileBendingMoment/maxBendingMoment;  % Max Bending Moment w/tension
    min(glueStressSFS); % Max Glue Stress 
    IBN.maxWallShearForce/maxShearForce; % Max Shear Force (for wall) 
    IBN.maxTopLocalMoment/maxBendingMoment; %case 1
    IBN.maxTopEdgeLocalMoment/maxBendingMoment; %case 2
    IBN.maxCase3Moment/maxBendingMoment; %case 3
    IBN.maxShearThinPlateBuckleStress/IBN.nodeMaxShearStress % case 4
    glueStressSFS(end) % assume last term corresponds to glue force. 
    ];
    bridgeNodeContainer(nodeNumber).safetyFactors = abs(safetyFactorArray);
end

%% Display worst failure mode 
% Finding the Minimum Value: 
[minimumSafetyFactorRow, failTypeArray] = min([bridgeNodeContainer.safetyFactors]); %find value of fail type and corresponding min
[minimumSafetyFactor, location] = min(minimumSafetyFactorRow);
failType = failTypeArray(location); 
failLocation =max([(location*simConfigs.dx-1),0]);  %offset by one
%% Displaying Value 

disp(" Minimum Safety Factor: "+ minimumSafetyFactor)

function displayFailureMode(failMode, failLocation,currentLoad, safetyFactor)
switch failMode
    case 1
        disp("Failed in Compression from Flexural Stress at " +failLocation +" mm from the left")
    case 2
        disp("Failed in Tension  from Flexural Stress at " +failLocation +" mm from the left")
    case 3
        disp("Glue Failure at " +failLocation +" mm from the left")
    case 4
        disp("Wall Shear Failure at " +failLocation +" mm from the left")
    case 5
        disp("Failed from Case 1 Plate Buckling at " +failLocation +" mm from the left")
    case 6
        disp("Failed from Case 2 Plate Buckling at " +failLocation +" mm from the left")
    case 7
        disp("Failed from Case 3 Plate Buckling at " +failLocation +" mm from the left")
    case 8
        disp("Failed from Case 4 Plate Buckling at " +failLocation +" mm from the left")
    case 9
        disp("Failed from Glue Shear Failure (glue tab) at " + failLocation+ "mm from the left")
end
disp("Max Possible Total Bridge Load:"+ currentLoad*safetyFactor +"N")
disp("With a current safety factor of "+safetyFactor+" w/ current loads")
disp(newline)
end 

displayFailureMode(failType,failLocation,totalTrainWeight, minimumSafetyFactor)

%% Displaying Other Failure Modes
disp("====================")
disp("All Fail Modes")
disp("With a Train Weight of " + totalTrainWeight + "N:")
disp(" ")
for failureType = 1:height([bridgeNodeContainer.safetyFactors]) 
    buffer = [bridgeNodeContainer.safetyFactors] ;
    failureRow = buffer(failureType,:);
    [minimumSafetyFactor, location] = min(failureRow);
    
    subFailLocation =max([(location*simConfigs.dx-1),0]);
    displayFailureMode(failureType,subFailLocation,totalTrainWeight, minimumSafetyFactor)
end


%% Plots
x = linspace(0,simConfigs.L,simConfigs.resolution+1);
% Flexural Stress Plots
figure(Name="Flexural Stress FMs",NumberTitle="off") 
hold on
set(gca, 'YDir', 'reverse')
plot(x,maxBendingMomentdata)
plot(x,[bridgeNodeContainer.maxCompressiveBendingMoment])
plot(x,[bridgeNodeContainer.maxTensileBendingMoment])
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;
title("Bending Moment vs Flexural Failure Modes")
legend("Bending Moment","Failure under Compressive Failure","Failure under Tensile Failure")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")

hold off

% Shear Stress Plots
% Glue Stress Plots (per location of glue) 

figure(Name="Glue Shear FMs",NumberTitle="off") 
hold on
plot(x,abs(maxShearForceData))
legend("Max Shear Force")
bridgeMaxGlueShearForceContainer =[bridgeNodeContainer.maxGlueShearForce]; 
for glueShearCaseNumber = 1:height(bridgeMaxGlueShearForceContainer)
    glueShearForceRow = bridgeMaxGlueShearForceContainer(glueShearCaseNumber, :) ;
    plot(x, glueShearForceRow,"DisplayName",("Glue Max Shear Section #" + glueShearCaseNumber)) 
end
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;

xlabel("Distance along Beam(mm)")
ylabel("Shear Force (N)")
title("Shear Force vs Glue Failure Modes")
hold off

figure(Name="Wall Shear FMs",NumberTitle="off") 
hold on
plot(x,abs(maxShearForceData))
plot(x,[bridgeNodeContainer.maxWallShearForce])
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;
title("Shear Force vs Wall Shear Failure")
legend("Shear Stress","Wall Shear Failure")
ylabel("Shear Force (N)")
xlabel("Distance along Beam (mm)")
hold off 

figure(Name="Case 1 Plate Buckling FMs",NumberTitle="off") 
hold on
set(gca, 'YDir', 'reverse')
plot(x,maxBendingMomentdata)
plot(x,[bridgeNodeContainer.maxTopLocalMoment])
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;
title("Bending Moment vs Main Deck Local Buckling(?)")
legend("Bending Moment","Main Deck Local Buckling Failure")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")

hold off

figure(Name="Case 2 Plate Buckling FMs",NumberTitle="off") 
hold on
set(gca, 'YDir', 'reverse')
plot(x,maxBendingMomentdata)
plot(x,[bridgeNodeContainer.maxTopEdgeLocalMoment])
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;
title("Bending Moment vs Main Deck (Edge) Local Buckling(?)")
legend("Bending Moment","Main Deck (Edge) Local Buckling(?)Edge Local Shear Failure")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")

hold off

figure(Name="Case 3 Plate Buckling FMs",NumberTitle="off") 
hold on
set(gca, 'YDir', 'reverse')
plot(x,maxBendingMomentdata)
plot(x,[bridgeNodeContainer.maxCase3Moment])
yline(0)
ax = gca;
ax.YAxis.Exponent = 0;
title("Bending Moment vs Case 3 Max Moment")
legend("Bending Moment","Web Compression Failure *for one section* (Case 3)")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")

hold off

figure(Name="Case 4 Plate Buckling FMs",NumberTitle="off") 
hold on
plot(x,abs([bridgeNodeContainer.nodeMaxShearStress]))
plot(x,[bridgeNodeContainer.maxShearThinPlateBuckleStress])
yline(0)
ax = gca;
title("Shear Stress vs max Case 4 Shear Stress")
legend("Max Shear Stress","Thin Plate Buckling Max Shear Stress")
ylabel("Shear Stress (MPa)")
xlabel("Distance along Beam (mm)")
hold off

%% Bridge Cross-Section Views
figure(Name="Elevation View",NumberTitle="off") 
hold on
set(gca, 'YDir', 'reverse')
ylim([-100 500])
yline(0,"DisplayName","Top of Bridge")
plot(x,[bridgeNodeContainer.deckThickness],"DisplayName","Bottom of Deck")
plot(x,[bridgeNodeContainer.sectionHeight], "DisplayName","Bottom of Bridge")
plot(x,[bridgeNodeContainer.nodeCentroid], "DisplayName","Node Centroid Depth")
ax = gca;
title("Elevation View")

for memberNumber = 1:length(bridgeDiaphragmLocations)
    bridgeDiaphragmX = bridgeDiaphragmLocations(memberNumber); % get location of bridge diaphragm 
    line([bridgeDiaphragmX bridgeDiaphragmX],[0 bridgeNodeContainer(bridgeDiaphragmX).sectionHeight],'HandleVisibility', 'off')
end
legend() 
ylabel("Height (mm)")
xlabel("Distance along Beam (mm)")
hold off


%% Original BMD and SFD Plots
x_space = linspace(1,simConfigs.L,resolution+1);
figure(Name="SFE",NumberTitle="off")
hold on
plot(x_space,maxShearForceData)
plot(x_space,abs(maxShearForceData),"--")
yline(0)
legend("Shear Force Envelope", "abs(Shear Force Envelope)")
ylabel("Shear Force (N)")
xlabel("Distance along Beam (mm)")
hold off



figure(Name="BME",NumberTitle="off")
hold on
plot(x_space,maxBendingMomentdata)
set(gca, 'YDir', 'reverse')
yline(0)
legend("Bending Moment")
ylabel("Bending Moment (N*mm)")
xlabel("Distance along Beam (mm)")
hold off

