function [poly, description] = arbitraryWoundPolygon()
%ARBITRARYWOUNDPOLYGON Wound outline for arbitrary_geometry_5
% (polygon vertices in box coordinates, box 15 x 15).
description = 'Non-convex L-shape (arm width 2.2)';
poly = [5.0 5.0; 10.0 5.0; 10.0 7.2; 7.2 7.2; 7.2 10.0; 5.0 10.0];
end
