function scooter_nofield( filename )

% run the SCOOTER program
%
% usage: scooter( filename )
% where filename is the environmental file

runat( 'scooter', [ '"' filename '"' ] );
