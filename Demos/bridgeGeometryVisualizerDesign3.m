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


design3= [
    constructBridgeGeometryObject(1.27,72.46,5.08,90-1.27) %web tall right (USED IN CALCS)
    constructBridgeGeometryObject(10,0,0,0) %purely for overhangs (USED IN CALCS)
    constructBridgeGeometryObject(100,1.27,0,0) %main deck / span
    constructBridgeGeometryObject(100,1.27,1.27,0) %main deck / span
    constructBridgeGeometryObject(6.27,1.27,3.81,10) %glue tab 
    constructBridgeGeometryObject(6.27,1.27,3.81,83.73) %glue tab
    constructBridgeGeometryObject(1.27,72.46,5.08,10)  %web member left
    constructBridgeGeometryObject(80,1.27,76.27+1.27,10) %bottom
    constructBridgeGeometryObject(80,1.27,1.27*2,10) %under main deck
    ];


designToShow = design3; %swap between the arrays above to see other designs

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