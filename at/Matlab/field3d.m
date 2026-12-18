function field3d( filename )

% run the field3d program
%
% usage: field3d( filename )
% where filename is the field3d flp file

% (no '> file.prt' redirect: the print file is opened inside the Fortran code)
runat( 'field3d', [ '"' filename '"' ] );