function krakenc_nofield( filename )

% run the KRAKENC program
%
% usage: krakenc( filename )
% where filename is the environmental file


runat( 'krakenc', [ '"' filename '"' ] );

