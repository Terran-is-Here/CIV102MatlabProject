clc, clear, clf
close all
%% Geometry Functions 
% Implemented from the main briddgeanalyzer file, mainly since these can be
% used for verifying if designs are being parsed properly. 
% Intended for verifying that a translation from a CAD file to this
% progra

% Wrapper function which provides named fields for objects.
% Height and width are per usual, initial Y value should be measured from
% the top.
function bridgeGeometryObject = constructBridgeGeometryObject(width, height, initialYValue,initialHorizontalPosition)
arguments
    width (1,1) double
    height (1,1) double
    initialYValue (1,1) double
    initialHorizontalPosition (1,1) double %used for display
end  
bridgeGeometryObject = struct( ...
    "width",width, ...
    "height",height, ...
    "initialYValue",initialYValue, ...
    "initialHorizontalPosition", initialHorizontalPosition);
end

% returns a set of column vectors [x;y] corresponding to a polyshape object
% for some bridgeGeometryObject
function [pointXs, pointYs]= getRectangularPolygon(bridgeGeometryObject) 
    xInitial = bridgeGeometryObject.initialHorizontalPosition;
    yInitial = bridgeGeometryObject.initialYValue; 
    height = bridgeGeometryObject.height; 
    width = bridgeGeometryObject.width;
    pointXs = [xInitial, xInitial, xInitial+width xInitial+width];
    pointYs = [yInitial, yInitial + height, yInitial+height, yInitial];
end 



% Using an example design (Design 1) 


% Objects are: 
% width, height, initialYvalue, initialHorizontalPosition
% Object 1 is used as the basis for the web member buckling, 
% Object 2 is used as the basis for the Case 2 calculations (mainly it's
% width 
% All other important members can be put in an arbitrary structure. 
bridgeDesign3_Spine = [
    % Used for actual geometry  calculations
    constructBridgeGeometryObject(1.27,97.46-2.54,1.27+1.27*2,82.5-1.27) %web tall right
    constructBridgeGeometryObject(17.5,0,0,0) %purely for overhangs

    % Main Deck Objects
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(100,1.27,1.27,0) %main deck / span
    constructBridgeGeometryObject(65,1.27,1.27+1.27,17.5) %main deck / span

    %Spine Flat
    constructBridgeGeometryObject(22.3*2,1.27,1.27*3,27.77)

    %spine vertical
    constructBridgeGeometryObject(1.27,15,1.27+1.27*2+1.27,50-1.27)% vertical part
    constructBridgeGeometryObject(1.27,15,1.27+1.27*2+1.27,50)% vertical part

    % Glue Tabs 
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,18.77)
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,72.13)

    % web 
    constructBridgeGeometryObject(1.27,97.46-2.54,1.27+1.27*2,17.5) %web tall left

    % bottom
    constructBridgeGeometryObject(65,1.27,98.73,17.5)      
    ];

bridgeDesign3_SpineLess = [
    % Used for actual geometry  calculations
    constructBridgeGeometryObject(1.27,97.46-2.54,1.27+1.27*2,82.5-1.27) %web tall right
    constructBridgeGeometryObject(17.5,0,0,0) %purely for overhangs

    % Main Deck Objects
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(100,1.27,1.27,0) %main deck / span
    constructBridgeGeometryObject(65,1.27,1.27+1.27,17.5) %main deck / span

    %Spine Flat
    constructBridgeGeometryObject(22.3*2,1.27,1.27*3,27.77)
    % Glue Tabs 
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,18.77)
    constructBridgeGeometryObject(9,1.27,1.27+1.27*2,72.13)

    % web 
    constructBridgeGeometryObject(1.27,97.46-2.54,1.27+1.27*2,17.5) %web tall left

    % bottom
    constructBridgeGeometryObject(65,1.27,98.73,17.5)      
    ];


design0 = [
    constructBridgeGeometryObject(1.27,72.46,2.54,90-1.27) %web tall right (USED IN CALCS)
    constructBridgeGeometryObject(10,0,0,0) %purely for overhangs (USED IN CALCS)
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(6.27,1.27,1.27,10) %glue tab 
    constructBridgeGeometryObject(6.27,1.27,1.27,83.73) %glue tab
    constructBridgeGeometryObject(1.27,72.46,2.54,10)  %web member left
    constructBridgeGeometryObject(80,1.27,75,10)      % bottom piece
    ];


designToShow = design0; %swap between the arrays above to see other designs

figure(1) 
hold on
set(gca, 'YDir', 'reverse')
for bridgeSection = 1:length(designToShow) 
    bridgeObject = designToShow(bridgeSection);
    
    [pointXs, pointYs] = getRectangularPolygon(bridgeObject); 
    text((pointXs(3)-pointXs(1))*0.5+pointXs(1),(pointYs(3)-pointYs(1))*0.5 + pointYs(1),"Object"  + bridgeSection, "HorizontalAlignment","center")
    pgon = polyshape(pointXs, pointYs);
    plot(pgon)
end
xlabel("mm")
ylabel("mm")
hold off