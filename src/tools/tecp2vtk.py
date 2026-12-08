#!/usr/bin/env python
#
#     ---------------------------------------------------- 
#    
#     Conversion of Tecplot (ascii) input files to VTK files 
#     (c)   coded by Ercan Guerses,    Caltech, (2008-2009)
#     (c) revised by Serdar Goektepe, Stanford, (2009-2010)
#     (c) revised by Michaela Gehling, David Koch, Maik Schenke 1.9.2011
#
#     ----------------------------------------------------    

import sys, re, string, os, shutil

# check if the input file name is given
if len(sys.argv) < 2:
	print "Usage: python try.py inputfilename [outputfilename]"
	sys.exit(0)

# if only input file is given
# output file has the same name with vtk extension as the base name
print "Argumente gefunden: " + str(len(sys.argv))
if len(sys.argv) == 2:
	name = sys.argv[1]
	check = name.find(".") 
	if check != -1:
		name1 = name.split(".") 
#		Aufteilen in Dateiname und Dateiformat
		oldext = '.' + name1[1] 
		newfile = name.replace(oldext, ".vtk") 
#		Dateiformat ersetzen
		DIR = name1[0].upper() + '_VTKFILES' 
# dateiname in grossbuchstaben ersetzen
	else: 
		newfile = name + '.vtk'
		DIR = name.upper() + '_VTKFILES'  
# check if the output file name is given
if len(sys.argv) == 3:
	name = sys.argv[2]
	check = name.find(".")
	if check != -1:
		name1 = name.split(".")
		oldext = '.' + name1[1]
		newfile = name.replace(oldext, ".vtk")
		DIR = name1[0].upper() + '_VTKFILES'        
		# Name der Ausgabedatei aendern
	else:
		newfile = name + '.vtk'
		DIR = name.upper() + '_VTKFILES'
# open the input file
file_in  = file(sys.argv[1],"r") 

# find the number of ZONES in tecplot file and rewind the file
NZONES = file_in.read().count("ZONE")
file_in.seek(0) 

# read the first three header lines of tecplot file
line1 = file_in.readline()
# Einlesen der Variablen bis zur Leerzeile
line2 = []
dummy = file_in.readline()
while dummy != "\n":
	dummy = dummy.replace('\n', '')
	dummy = dummy.replace('"', '')
	line2.append(dummy)
	dummy = file_in.readline()
line2[0] = line2[0].replace('VARIABLES\t= ', '')

# check number of variables to be visualized an store the names
numvar = len(line2)
variables = line2
file_in.readline()
line3 = file_in.readline()

# get the positions of impotant information
start1 = line3.find('N=')
start2 = line3.find('E=')
start3 = line3.find('F=')
start4 = line3.find('ET=')
end1 = line3.find(',', start1, start2)
end2 = line3.find(',', start2, start3)
end3 = line3.find(',', start3, start4)

# check if they are given in the assumed order
assert(start1 < start2)
assert(start2 < start3)
assert(start3 < start4)

# Read number of nodes, cells element type
Ntxt  = line3[start1+2:end1]
Etxt  = line3[start2+2:end2]
Ftxt  = line3[start3+2:end3]
ETtxt = line3[start4+3:]
# Ausgabe in ganzzahligen Werten
N = int(Ntxt)
E = int(Etxt)

# Check tecplot input file for the object
ETtxt = ETtxt.upper()
if ETtxt == "BRICK\n":
	node_perel = 8
	el_type = 12
elif ETtxt == "QUADRATICQUAD\n":
	node_perel = 8
	el_type = 23
elif ETtxt == "TETRAHEDRON\n":
	node_perel = 4
	el_type = 10
elif ETtxt == "TETRAHEDRONQUAD\n":
	node_perel = 10
	el_type = 24
elif ETtxt == "HEXAHEDRONQUAD\n":
	node_perel = 20
	el_type = 25
elif ETtxt == "TRIANGLE\n":
	node_perel = 3
	el_type = 5
elif ETtxt == "TRIANGLEQUAD\n":
	node_perel = 6
	el_type = 22
elif ETtxt == "QUADRILATERAL\n":
	node_perel = 4
	el_type = 7

# Create a directory to move all newly generated .vtk files
# check whether the directory already exists
if not os.path.isdir(DIR):    
	os.mkdir(DIR)
# Fortfahren oder abbrechen?
else:
	print 'WARNING: directory already exists'
	name = raw_input("shall I continue or abort: (c/a) ")
	if name == 'c':
		pass
	else:
		print 'Aborting!'
		sys.exit(0)

# loop over the zones
for zones in range(0, NZONES):        
    # skip the header for subsequent zones
    if zones != 0:
        file_in.readline()

    # read the coordinates, displacements and all other fields
    # col-spalte, row-zeile
    count = 0
    coor = [[0 for col in range(3)] for row in range(N)]
    disp = [[0 for col in range(3)] for row in range(N)]
    defm = [[0 for col in range(3)] for row in range(N)]
    fields = [[0 for col in range(numvar)] for row in range(N)]
    while count < N:
	line = file_in.readline()
	list = line.split()
	for i in range(0, 3):        
		coor[count][i] = list[i]
#            disp[count][i] = list[i+3]
#            defm[count][i] = list[i] + list[i+3]
	for i in range(0, numvar):        
		fields[count][i] = list[i]
#        coor[count][2] = 0.0000  # for 2d problems hard-coded
	count = count + 1
  
   # read the connectivity
    count = 0
    connect = [[0 for col in range(node_perel)] for row in range(E)]
    line = file_in.readline()
    while count < E:
	line = file_in.readline()
	list = line.split()
	for i in range(0, node_perel):
		connect[count][i] = int(list[i]) - 1        
	count = count + 1

    # open output file
    tmp = newfile.split(".")
    outfile = tmp[0] + str(zones+1) + '.' + tmp[1]
    print "outputfile: " ,outfile
    file_out = file(outfile,"w")
    
    # write output file
    # write headers
    file_out.write("# vtk DataFile Version 3.1\n")
    file_out.write("this is an example file created for VisuSimple\nASCII\n")
    file_out.write("DATASET UNSTRUCTURED_GRID\n")

    # write coordinates of points 
    file_out.write("POINTS ")
    file_out.write(str(N))
    file_out.write(" FLOAT\n")
    for i in range(N):
	for j in range(0, 3):
		file_out.write(str(coor[i][j]))
		file_out.write(" ")    
	file_out.write("\n")

    # write element (cell) connectivities    
    file_out.write("\nCELLS ")
    file_out.write(str(E))
    file_out.write(" ")
    file_out.write(str(E*(node_perel+1)))
    file_out.write("\n")
    for i in range(E):
	file_out.write(str(node_perel))
	file_out.write(" ")
	for j in range(0, node_perel):
		file_out.write(str(connect[i][j]))
		file_out.write(" ")    
	file_out.write("\n")

    # write cell types
    file_out.write("\nCELL_TYPES ")
    file_out.write(str(E))
    file_out.write("\n")
    for i in range(E):
	file_out.write(str(el_type))
	file_out.write(" ")
    file_out.write("\n")

    # write field variables to visualize
    file_out.write("\nPOINT_DATA ")
    file_out.write(str(N))
    for i in range(numvar):
	file_out.write("\nSCALARS ")
	file_out.write(variables[i])
	file_out.write(" float\n")
	file_out.write("LOOKUP_TABLE default\n")
	for j in range(N):
		file_out.write(str(fields[j][i]))
		file_out.write(" ")    
	file_out.write("\n")    

    # Close the output file
    file_out.close()

    # move the output file
    shutil.move(outfile, DIR)


# Close the input file
file_in.close()


#file_out.write(" VECTORS DISPLACEMENT float\n")
#for i in range(N):
#    for j in range(0, 3):
#        file_out.write(str(disp[i][j]))
#        file_out.write(" ")    
#    file_out.write("\n")

#for row in matrix10x10:
#    print row


