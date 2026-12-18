function krakel( filename )

% run the KRAKEL program
%
% usage: krakel( filename )
% where filename is the environmental file (without the extension)

runat( 'krakel', [ '"' filename '"' ] );

runat( 'field', [ '"' filename '" < field.flp > field.prt' ] );

