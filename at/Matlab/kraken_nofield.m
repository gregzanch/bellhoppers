function kraken_nofield( filename )

% run the KRAKEN program
%
% usage: kraken( filename )
% where filename is the environmental file (without the extension)

runat( 'kraken', [ '"' filename '"' ] );
