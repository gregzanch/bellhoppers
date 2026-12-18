function bounce( filename )

% run the BOUNCE program
%
% usage: bounce( filename )
% where filename is the environmental file

runat( 'bounce', [ '"' filename '"' ] );

