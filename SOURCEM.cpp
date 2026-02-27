/*
         *******************************************************
         *                                                     *
         *                       SOURCE                        *
         *                                                     *
         *                     Version 1.5                     *
         *                                                     *
         * For Analyzing and Designing Electron or Ion Sources *
         *                                                     *
         *  Copyright (c) Munro's Electron Beam Software Ltd   *
         *                                                     *
         *                    February 1999                    *
         *                                                     *
         *******************************************************



 ======================================================================

                              Program SOURCEM

   For plotting the finite element mesh layout of electron or ion source

 ======================================================================

*/

    
/**********************************************************************/
/**********************************************************************/


                         /* include files */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <ctype.h>
#include "plot.h"



/**********************************************************************/
/**********************************************************************/



/*  global parameters  */

#define MMAX   100  /* maximum permitted number of electrode blocks */


                 /* global structures */

struct array_dimensions
{
  int imax, jmax, imm, jmm, ijm, ijmm;
}
arrd;

struct title_data
{
  char title[133], root[31], keywords[48][26];
}
title;

struct parameters_data
{
  char   units;
  double pi;
}
param;

struct mesh_data
{
  double *z, *r, *rcz, *rcr;
}
mesh;


struct source_coordinate_data
{
  double  *z, *r;
  int    il, jl, ip, jp, jcolumn, irow;
  int    *mp, *np;
}
coor;

struct plot_parameters
{
  double width, height;
  double zcen, rcen, scale, zmin, zmax, rmin, rmax;
  int    igt, ihp, ips, imesh;
  int    jae[MMAX+1], jbe[MMAX+1], iae[MMAX+1], ibe[MMAX+1];
  int    jad[MMAX+1], jbd[MMAX+1], iad[MMAX+1], ibd[MMAX+1];
}
plot;

struct plot_boundary_parameters
{
  double ya, yb;
}
boun;


/**********************************************************************/
/**********************************************************************/


                   /* global file pointers */

FILE*  dat_file;


/**********************************************************************/
/**********************************************************************/


                    /* function prototypes */

void display_heading(void);
void open_data_files (int argc, char *argv[]);
FILE* open_one_file(char *root, char *extension, char *mode);
void set_keywords (void);
void check_spelling_of_keywords (void);
void reset_ctest (char ctest[], char ctest0[], int k);
int  check_keywords (char ctest[], int it1, int it2);
void set_array_dimensions(void);
int  find_line(FILE *fp, char key_word[31], char line[], int *it);
int  read_line(FILE *unit, double value[]);
void error_message(char s[]);
void allocate_memory(void);
int  *new_int_vector( int nl, int nh);
double *new_double_vector( int nl, int nh);
void delete_int_vector( int *p, int nl);
void delete_double_vector( double *p, int nl);
void read_title(void);
void read_units(void);
void read_mesh_data(void);
void read_one_table_data(double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit);
void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2);
void set_z_and_r_coordinates(int m[], int n[], int i, int j, int nrow);
void set_mesh_point_coordinates (double z[], double r[], double za, double ra,
     double zb, double rb, double zc, double rc, double zd, double rd,
     double rcl, double rcr, double rct, double rcb, double rc1, double rc2,
     double ax, int ja, int jb, int ia, int ib);
void straight_line_or_circle_arc(double *px, double *py, double x1, double y1,
     double x2, double y2, double rc, double t, double slt);
double arctan2(double y, double x);
void compact_coordinate_values(double z[], int ip, int jp);
void plot_mesh_layout(void);
void read_plot_data(void);
void set_recommended_value(double *zc, double *rc, double *scale0);
void round_scale( double *scale);
void initialise_graphics(void);
void plot_box(double xmin, double xmax, double ymin, double ymax);
void plot_finite_element_mesh(void);
void plot_mesh_lines(int ja, int jb, int ia, int ib);
void plot_line(double x[], double y[], int n1, int n2);
void plot_electrodes_and_dielectrics(void);
void write_scale_value(void);
double real_close_to_a_factor_of_integer(double x);
void write_title(void);
int  read_key (int old_value);
int  getline(char *line, int max);
double get_double(double old_value);


/*********************************************************************/
/*********************************************************************/


                        /*  main program  */


int main (int argc, char *argv[])

{
  display_heading();

  open_data_files (argc, argv);

  set_keywords ();

  check_spelling_of_keywords ();

  set_array_dimensions();

  allocate_memory();

  read_title();

  read_units();

  read_mesh_data();

  plot_mesh_layout();

  return (0);

}


/**********************************************************************/
/**********************************************************************/


void display_heading(void)

{
  printf("\n\n");

  printf("     ******************************************************************\n");
  printf("     *                                                                *\n");
  printf("     *                          SOURCE V1.5                           *\n");
  printf("     *                                                                *\n");
  printf("     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf("     *                                                                *\n");
  printf("     * Copyright (C) Munro's Electron Beam Software Ltd February 1999 *\n");
  printf("     *                                                                *\n");
  printf("     ******************************************************************\n");

  printf("\n\n");

  printf("         Program SOURCEM   For Plotting Finite Element Mesh Layout\n");
  printf("         ---------------   ---------------------------------------\n");
  printf("                           of Electron or Ion Sources\n");
  printf("                           --------------------------\n");

  printf("\n\n");

}


/**********************************************************************/
/**********************************************************************/


void open_data_files (int argc, char *argv[])

{
  if (argc > 1)
    strcpy (title.root, argv[1]);
  else
  {

    printf ("\nEnter Root Filename:   ");
    gets(title.root);
  }

  printf("\nOpening files:\n");

  dat_file = open_one_file( title.root, "dat", "r");

  /* set the default name of title as root filename */

  strcpy (title.title, title.root);

}


/**********************************************************************/
/**********************************************************************/


FILE* open_one_file(char *root, char *extension, char *mode)

{
  char filename[35], *io;
  FILE *fp;

  strcpy (filename, root);
  strcat (filename, ".");
  strcat (filename, extension);

  io = (*mode == 'r') ?  " input" : "output";

  fp = fopen (filename, mode);

  if (fp)
  {
    printf("     %s    (%6s) \n", filename, io);
    return fp;
  }
  else
  {
    printf("\n***** Error - can\'t open %s file:  %s \n", io, filename);
    exit(1);
    return (0);
  }

}


/**********************************************************************/
/**********************************************************************/


void set_keywords (void)

{
  strcpy( title.keywords[1],  "title");
  strcpy( title.keywords[2],  "units");
  strcpy( title.keywords[3],  "unit");
  strcpy( title.keywords[4],  "rotational symmetry");
  strcpy( title.keywords[5],  "planar symmetry");
  strcpy( title.keywords[6],  "with axis");
  strcpy( title.keywords[7],  "without axis");
  strcpy( title.keywords[8],  "electrostatic lens");
  strcpy( title.keywords[9],  "cathode");
  strcpy( title.keywords[10], "ion emission");
  strcpy( title.keywords[11], "gas ion emission");
  strcpy( title.keywords[12], "liquid metal ion emission");
  strcpy( title.keywords[13], "magnetic lens");
  strcpy( title.keywords[14], "space charge");
  strcpy( title.keywords[15], "relativity");
  strcpy( title.keywords[16], "energy spread");
  strcpy( title.keywords[17], "iccg accuracy");
  strcpy( title.keywords[18], "emission edge definition");
  strcpy( title.keywords[19], "save trajectories");
  strcpy( title.keywords[20], "exit plane");
  strcpy( title.keywords[21], "entrance plane");
  strcpy( title.keywords[22], "region");
  strcpy( title.keywords[23], "temperature");
  strcpy( title.keywords[24], "work function");
  strcpy( title.keywords[25], "richardson constant");
  strcpy( title.keywords[26], "emission ability");
  strcpy( title.keywords[27], "mass");
  strcpy( title.keywords[28], "charge");
  strcpy( title.keywords[29], "heat of evaporation");
  strcpy( title.keywords[30], "ionisation potential");
  strcpy( title.keywords[31], "ionization potential");
  strcpy( title.keywords[32], "lmis coefficient");
  strcpy( title.keywords[33], "tip radius");
  strcpy( title.keywords[34], "protrusion length");
  strcpy( title.keywords[35], "shape factor");
  strcpy( title.keywords[36], "emission current");
  strcpy( title.keywords[37], "liquid density");
  strcpy( title.keywords[38], "surface tension");
  strcpy( title.keywords[39], "axial flux densities");
  strcpy( title.keywords[40], "position");
  strcpy( title.keywords[41], "excitation");
  strcpy( title.keywords[42], "rays");
  strcpy( title.keywords[43], "cycles");
  strcpy( title.keywords[44], "time step factor");
  strcpy( title.keywords[45], "convergence");
  strcpy( title.keywords[46], "damping");
  strcpy( title.keywords[47], "mesh");

}


/**********************************************************************/
/**********************************************************************/


void check_spelling_of_keywords (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while (fgets (ctest0, 132, dat_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keywords (ctest, 1, 47);

    if (strlen(ctest) == 0) continue;

    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .dat file\n",line);
      exit(1);
    }
    else if (icheck == 47)  break;
  }

  if (icheck != 47)
  error_message("Keyword MESH has not been specified in .dat file");

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


void reset_ctest (char ctest[], char ctest0[], int k)

{
  int i, j, ispace = 0;

  /* check if there are double slashes in the line */
  /* and remove the charaters afterwards           */

  for (i = 0; i < k; ++i)
  if (ctest0[i] == '/' && ctest0[i+1] == '/')
  {
    ctest0[i] = '\0';
    for (j = i+1; j <= k; ++j)  ctest0[j] = ' ';
    break;
  }

  /* set the number of spaces at the beginning of the line */

  for (i = 0; i <= k; ++i)
  {
    ispace = i;
    if (!isspace(ctest0[i])) break;
  }

  /* remove spaces at the beginning of the line and change to lower case */

  for (i = 0; i <= k-ispace; ++i)
    ctest[i] = (char)tolower ((int)ctest0[i+ispace]);

}


/**********************************************************************/
/**********************************************************************/


int check_keywords (char ctest[], int it1, int it2)

{
  int  i, k = 0, length;

  /* loop for each keyword and compare with ctest */

  for (i = it1; i <= it2; ++i)
  {
    length = strlen(title.keywords[i]);
    if (!strncmp(ctest, title.keywords[i], length))
    {
      k = i;
      break;
    }
  }

  return k;

}


/*********************************************************************/
/*********************************************************************/


/* set_array_dimensions for setting the array dimensions */
/* from input data file dat_file                         */

void set_array_dimensions(void)

{
  int    nvalues;
  double value[250];
  int    it, ifound;
  char   line[133];

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &it);
  if (ifound == 0) error_message ("Keyword <<Mesh>> has not been specified");

  /*  read maximum mesh line number jmax in z direction  */

  nvalues   = read_line (dat_file, value);
  arrd.jmax = (int)value[nvalues];

  /*  read maximum mesh line number imax in r direction  */

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;
    arrd.imax = (int)value[1];
  }

  rewind (dat_file);

  /*  set some relevant array dimensions  */

  arrd.imm  = 2*arrd.imax - 1; /* maximum mesh point number in r direction */
  arrd.jmm  = 2*arrd.jmax - 1; /* maximun mesh point number in z direction */
  arrd.ijm  = arrd.imax*arrd.jmax; /* maximum total mesh line number */
  arrd.ijmm = arrd.imm*arrd.jmm;   /* maximum total mesh point number */

}


/**********************************************************************/
/**********************************************************************/


int find_line(FILE *fp, char key_word[31], char line[], int *it)

{
  int  i, ifound = 0, line_number, length, ispace = 0;
  char word[133];

  rewind (fp);

  length = strlen(key_word);

  if (length > 30)  error_message ("key word too long");
  else  *it = length;

  line_number = 0;

  while (fgets (line, 132, fp) != NULL)
  {
    ++line_number;

    for (i = 0; i <= 132; ++i)
    {
      ispace = i;
      if (!isspace(line[i])) break;
    }

    for (i = 0; i < length; ++i) word[i] = (char)tolower (line[i+ispace]);

    if (!strncmp(key_word, word, length))
    {
      *it += ispace;
      ifound = 1;
      break;
    }
  }

  if (ifound)  return (line_number);
  else         return (0);

}


/**********************************************************************/
/**********************************************************************/


/* read_line for reading the next line of data

    inputs:   unit = unit number

    outputs:  value[1...nvalues] = data values read
          return value       = number of data values read
*/


int read_line(FILE *unit, double value[])

{
  char a[250];
  int  nvalues, nindex, k, nread;
  int  nc;

  /* read next line of data from unit into array a */

  fgets (a, 250, unit);

  /* read data values into (value[k], k = 1, nvalues) */

  nvalues = 0;
  nindex  = 0;
  for (k = 1; k < 250; ++k)
  {   
    nread = sscanf (a+nindex, "%lg%n", &value[k], &nc);
    if (nread < 1) break;
    nindex += nc;
    ++nvalues;
  }

  return nvalues;

}


/**********************************************************************/
/**********************************************************************/


/* error_message for writing an error message and terminating the program */


void error_message(char s[])

{
  printf ("\nError - ");
  printf (s);
  printf ("\n");
  exit (1);

}


/*********************************************************************/
/*********************************************************************/


/* allocate_memory for allocating memory dynamically for source arrays */

void allocate_memory(void)

{

  printf ("\nAllocating memory for arrays\n");


  mesh.z   = new_double_vector (0, arrd.ijm+1);
  mesh.r   = new_double_vector (0, arrd.ijm+1);
  mesh.rcz = new_double_vector (0, arrd.ijm+1);
  mesh.rcr = new_double_vector (0, arrd.ijm+1);

  coor.z    = new_double_vector (0, arrd.ijmm+1);
  coor.r    = new_double_vector (0, arrd.ijmm+1);
  coor.mp   = new_int_vector (0, arrd.jmax+1);
  coor.np   = new_int_vector (0, arrd.imax+1);

}


/*********************************************************************/
/*********************************************************************/


int *new_int_vector( int nl, int nh)
{
  int *p;

  p = (int *)malloc( (nh-nl+1)*sizeof(int) );
  if (p == NULL)
  {
    printf("Out of memory while setting new int vector\n");
    exit(1);
  }

  return p-nl;
}


/*********************************************************************/
/*********************************************************************/


void delete_int_vector( int *p, int nl)
{
  free( (void *)(p+nl) );
}


/*********************************************************************/
/*********************************************************************/


double *new_double_vector( int nl, int nh)
{
  double *p;

  p = (double *)malloc( (nh-nl+1)*sizeof(double) );
  if (p == NULL)
  {
    printf("Out of memory while setting new double vector\n");
    exit(1);
  }

  return p-nl;
}


/*********************************************************************/
/*********************************************************************/


void delete_double_vector( double *p, int nl)
{
  free( (void *)(p+nl) );
}


/**********************************************************************/
/**********************************************************************/


void read_title(void)

{
  int  i, i1, it, ifound, length;
  char line[133];

  /* find a line starting with "title" */

  ifound = find_line(dat_file, "title", line, &it);

  if (ifound)
  {
    length = strlen(line);

    /* fing first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    title.title[i-i1] = line[i];
    title.title[length-i1+1] = '\n';
  }

}


/**********************************************************************/
/**********************************************************************/


/* read_units for reading the basic unit is millimetres or microns */

void read_units(void)

{
  int  i, i1, it, ifound, ifound1 = 0, length;
  char line[133], term[8];

  param.units = 'm';

  /* find a line starting with "units" */

  ifound = find_line(dat_file, "units", line, &it);
  if (ifound == 0) ifound1 = find_line(dat_file, "unit", line, &it);

  if (ifound || ifound1)
  {
    length = strlen(line);

    /* fing first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    if (strncmp(term, "mm", 2) == 0)  param.units = 'm';
    else if (strncmp(term, "micron", 6) == 0)  param.units = 'u';
    else error_message ("UNITS can only be specifies as mm or microns");

  }

}


/**********************************************************************/
/**********************************************************************/


/* read_mesh_data for reading the finite element mesh data from dat_file */

/* ncolumn = number of columns in mesh data table       */
/* nrow    = number of rows    in mesh data talbe       */
/* z[]     = z coordinates at each mesh point           */
/* r[]     = r coordinates at each mesh point           */
/* il      = number of mesh lines in r direction        */
/* jl      = number of mesh lines in z direction        */
/* ip      = number of mesh points in r direction       */
/* jp      = number of mesh points in z direction       */
/* m[]     = principal mesh line numbers in z direction */
/* n[]     = principal mesh line numbers in r direction */


void read_mesh_data(void)

{
  int    mcolumn, mrow, ncolumn, nrow, i, j, ipjp, iaxis;
  int    *m, *n;
  double rc, zc0, zc, signrc;
  int    ifound, it;
  char   line[133];

  m  = new_int_vector (0, arrd.jmax+1);
  n  = new_int_vector (0, arrd.imax+1);

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &it);

  if (!ifound)  error_message("cannot find MESH as the beginning of FE mesh tables");

  /* read mesh.z[] = z-coordinates at principal mesh points */

  read_one_table_data (mesh.z, coor.mp, coor.np, &mcolumn, &mrow, dat_file);

  /* read mesh.r[] = r-coordinates at principal mesh points */

  read_one_table_data (mesh.r, m, n, &ncolumn, &nrow, dat_file);

  check_principal_mesh_numbers (coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow);

  /* read mesh.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data (mesh.rcz, m, n, &ncolumn, &nrow, dat_file);

  check_principal_mesh_numbers (coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data (mesh.rcr, m, n, &ncolumn, &nrow, dat_file);

  check_principal_mesh_numbers (coor.mp, coor.np, m, n, mcolumn, mrow, ncolumn, nrow);

  coor.jcolumn = ncolumn;
  coor.irow    = nrow;

  /* check and reset values of mesh.z and mesh.r near the axis, */
  /* when rcz near the axis != 0                                */

  for (j = 1; j <= ncolumn; ++j)
  {
    iaxis = (j-1)*arrd.imax + nrow;  
    rc    = mesh.rcz[iaxis-1];   /* radius of curvature */
    if (rc != 0.0)
    {
      if (j == 1) zc0  = mesh.z[iaxis] - rc; /* z position of radius of curvature */
      signrc = (rc > 0.0) ? 1.0 : -1.0;

      /* reset z and r coordinates on one principal line above the axis */
      /* to make sure this point is exactly on the circle               */

      zc = mesh.z[iaxis] - rc; /* z position of radius of curvature */

      if (fabs(zc-zc0) < 0.05*fabs(rc))
      {
        if (mesh.r[iaxis-1] > fabs(rc)) mesh.r[iaxis-1] = fabs(rc);
        mesh.z[iaxis-1] = zc0 + sqrt(rc*rc-mesh.r[iaxis-1]*mesh.r[iaxis-1])
                        * signrc;
      }
    }
  }

  /* set number of finite elements in z and r directions */

  coor.il = n[nrow]    - 1;
  coor.jl = m[ncolumn] - 1;

  if (coor.il > arrd.imax)
     error_message ("Too many mesh lines in r direction");
  if (coor.jl > arrd.jmax)
     error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  coor.ip = 2*coor.il + 1;
  coor.jp = 2*coor.jl + 1;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
      set_z_and_r_coordinates (coor.mp, coor.np, i, j, nrow);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (coor.z, coor.ip, coor.jp);
  compact_coordinate_values (coor.r, coor.ip, coor.jp);

  /* set r coordinates at the axis exactly to zero */

  ipjp = coor.ip*coor.jp;
  for (i = coor.ip; i <= ipjp; i += coor.ip)  coor.r[i] = 0.0;

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);

}


/**********************************************************************/
/**********************************************************************/


/* read_one_table_data for reading the mesh data in one table     */
/* aux[]    = array of data values in the table                   */
/* m[]      = array of principal mesh line numbers in z direction */
/* n[]      = array of principal mesh line numbers in r direction */
/* *ncolumn = number of columns in mesh data table                */
/* *nrow    = number of rows    in mesh data talbe                */
/* unit     = unit number                                         */


void read_one_table_data(double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit)

{
  int    nvalues, j;
  double *value;

  value = new_double_vector (0, arrd.jmax+1);

  /* read mesh line numbers in z direction */
  /* (nvalues = number of columns of data) */

  nvalues = read_line (unit, value);

  /* check nvalues has a suitable value */

  if (nvalues < 2)
     error_message ("Too few principal mesh lines in z direction");

  if (nvalues > arrd.jmax)
     error_message ("Too many principal mesh lines in z direction");

  /* store number of columns and mesh line numbers in z-direction */

  *ncolumn = nvalues;

  for (j = 1; j <= *ncolumn; ++j) m[j] = (int)value[j];

  /* read  n[]   = principal mesh line numbers in the r direction */
  /*       *nrow = number of rows in mesh data table              */
  /*       aux[] = coordinates at principal mesh points           */

  *nrow = 0;

  while(1)
  {
    nvalues = read_line (unit, value);

    if (nvalues == 0) break;

    if (nvalues != *ncolumn+1)
       error_message("Wrong number of coordinates in data table");

    if (++*nrow > arrd.imax)
      error_message ("Too many rows of coordinates in data table");

    n[*nrow] = (int)value[1];

    /* coords converted to metres */

    for (j = 1; j <= *ncolumn; ++j)
    if (param.units == 'u')
      aux[(j-1)*arrd.imax + *nrow] = 1.e-6 * value[j+1];
    else
      aux[(j-1)*arrd.imax + *nrow] = 1.e-3 * value[j+1];
  }

  delete_double_vector (value, 0);

}


/**********************************************************************/
/**********************************************************************/


/* check_principal_mesh_numbers for checking if the principal numbers */
/* are exactly same in two tables                                     */


void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2)

{
  int i;

  if (ncolumn2 != ncolumn)
  error_message ("different column numbers in two input data tables");

  if (nrow2 != nrow)
  error_message ("different row numbers in two input data tables");

  for (i = 1; i <=ncolumn; ++i)
  if (m2[i] != m[i])
  error_message ("different principal mesh numbers in two input data tables");

  for (i = 1; i <=nrow; ++i)
  if (n2[i] != n[i])
  error_message ("different principal mesh numbers in two input data tables");

}


/**********************************************************************/
/**********************************************************************/


/* set_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                    */
/* m[]     = principal mesh line numbers in z direction           */
/* n[]     = principal mesh line numbers in r direction           */


void set_z_and_r_coordinates(int m[], int n[], int i, int j, int nrow)

{
  int    ia, ib, ja, jb, iaxis, iaa, iba, iab, ibb;
  double fjba, rc1, rc2, ax, z10, z20;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;


  /* set mesh point numbers (ia, ib, ja, jb) on four edges of the block */

  ia   = 2*n[i-1] - 1;  /* mesh point number i on upper edge */
  ib   = 2*n[i]   - 1;  /* mesh point number i on lower edge */
  ja   = 2*m[j-1] - 1;  /* mesh point number j on  left edge */
  jb   = 2*m[j]   - 1;  /* mesh point number j on right edge */

  /* if the the radii of curvature near the axis are both positive   */
  /* and concentric, set the factor ax for exponential interpolation */

  iaxis = (j-2)*arrd.imax + nrow;
  rc1   = mesh.rcz[iaxis-1];
  rc2   = mesh.rcz[arrd.imax+iaxis-1];
  fjba  = 1.0 / (double)(jb-ja);
  ax    = 0.0;
  if (rc1 > 0.0 && rc2 > 0.0)
  {
    z10 = mesh.z[iaxis] - rc1;
    z20 = mesh.z[arrd.imax+iaxis] - rc2;
    if (fabs(z10-z20) < 0.001*rc2)  ax = pow( (rc2/rc1), fjba);
  }
  
  /* set z and r coordinates at four vertices of the block */

  iaa  = (j-2)*arrd.imax + i-1;  /* index number for upper left vertex */
  iba  = (j-2)*arrd.imax + i;    /* index number for lower left vertex */
  iab  = (j-1)*arrd.imax + i-1;  /* index number for upper right vertex */
  ibb  = (j-1)*arrd.imax + i;    /* index number for lower right vertex */

  zaa = mesh.z[iaa]; 
  zba = mesh.z[iba];
  zab = mesh.z[iab];
  zbb = mesh.z[ibb];

  raa = mesh.r[iaa];
  rba = mesh.r[iba];
  rab = mesh.r[iab];
  rbb = mesh.r[ibb];

  /* set radii of curvature at four sides of the block */

  rcl = mesh.rcz[iaa];  /* radius of curvature on  left edge */
  rcr = mesh.rcz[iab];  /* radius of curvature on right edge */

  rct = mesh.rcr[iaa];  /* radius of curvature on upper edge */
  rcb = mesh.rcr[iba];  /* radius of curvature on lower edge */

  /* set z and r coordinates of mesh points in the block */
  /* using Coons patch                                   */

  set_mesh_point_coordinates (coor.z, coor.r, zba, rba, zaa, raa,
    zbb, rbb, zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib);

}


/**********************************************************************/
/**********************************************************************/


/* set_mesh_point_coordinates for setting z and r coordinates         */
/* inside the block using Coons patch                                 */
/* a, b, c, d are lower-left, upper-left, lower-right and upper-right */
/* vertices respectively                                              */
/* rcl, rcr, rct, rcb are radii of curvature for left, right, upper   */
/* and lower boundaries respectively                                  */
/* rc1, rc2 are radii of curvature for left and right boundaries near */
/* the axis                                                           */
/* ax is the exponential factor                                       */


void set_mesh_point_coordinates (double z[], double r[], double za, double ra,
     double zb, double rb, double zc, double rc, double zd, double rd,
     double rcl, double rcr, double rct, double rcb, double rc1, double rc2,
     double ax, int ja, int jb, int ia, int ib)

{
  int    i, j;
  double fjba, fiba, rc21, rx, u, v;
  double p1x,  p2x,  p3x,  p4x,  p1y,  p2y,  p3y,  p4y;
  double p1x0, p1x1, p3x0, p3x1, p1y0, p1y1, p3y0, p3y1;

  /* set fjba and fiba */

  fjba = (double)(jb - ja);
  fiba = (double)(ib - ia);

  /* loops for each mesh point inside the block        */
  /* calculate the z and r coordinates and store them  */

  /* p1(t), p2(t), p3(t), p4(t) (t = 0 - 1) are Coons patch functions        */
  /* p10, p11, p30, p31 are the Coons patch function values at four vertices */

  straight_line_or_circle_arc (&p1x0, &p1y0, za, ra, zc, rc, rcb, 0.0, -1.0);
  straight_line_or_circle_arc (&p1x1, &p1y1, za, ra, zc, rc, rcb, 1.0, -1.0);
  straight_line_or_circle_arc (&p3x0, &p3y0, zb, rb, zd, rd, rct, 0.0, -1.0);
  straight_line_or_circle_arc (&p3x1, &p3y1, zb, rb, zd, rd, rct, 1.0, -1.0);

  rc21 = rc2 - rc1;
  for (j = ja; j <= jb; ++j)
  {
     if (ax == 0.0)  u  = (double)(j-ja)/fjba;
     else
     {
       rx = (j-ja == 2*((j-ja)/2)) ? rc1 * pow(ax, (double)(j-ja))
          : 0.5 * rc1 * (pow(ax, (double)(j-ja-1))+pow(ax, (double)(j-ja+1)));
       u  = (rx-rc1) / rc21;
     }
     straight_line_or_circle_arc (&p1x, &p1y, za, ra, zc, rc, rcb, u, -1.0);
     straight_line_or_circle_arc (&p3x, &p3y, zb, rb, zd, rd, rct, u, -1.0);

     for ( i = ia; i <= ib; ++i)
     {
       v  = 1.0 - (double)(i-ia)/fiba;
       straight_line_or_circle_arc (&p2x, &p2y, za, ra, zb, rb, rcl, v, 1.0);
       straight_line_or_circle_arc (&p4x, &p4y, zc, rc, zd, rd, rcr, v, 1.0);
       z[(j-1)*arrd.imm+i] = (1.0-v)*p1x + (1.0-u)*p2x + v*p3x + u*p4x
                           - (1.0-u)*(1.0-v)*p1x0 - u*(1-v)*p1x1
                           - (1.0-u)*v*p3x0 - u*v*p3x1;
       r[(j-1)*arrd.imm+i] = (1.0-v)*p1y + (1.0-u)*p2y + v*p3y + u*p4y
                           - (1.0-u)*(1.0-v)*p1y0 - u*(1-v)*p1y1
                           - (1.0-u)*v*p3y0 - u*v*p3y1;
      }
  }

}


/**********************************************************************/
/**********************************************************************/


/* straight_line_or_circle_arc for setting the x and y values */
/* for either a straight line or a circle arc                 */


void straight_line_or_circle_arc(double *px, double *py, double x1, double y1,
     double x2, double y2, double rc, double t, double slt)

{
  double xm, ym, dx, dy, ds, s0, xc, yc, theta1, theta2, theta, signrc;

  param.pi = 4.0*atan(1.0);

  /* for the straight line (rc == 0) */

  if (rc == 0.0)
  {
    *px = x1 + (x2-x1)*t;
    *py = y1 + (y2-y1)*t;
  }

  /* for the cirvle arc (rc != 0) */
  else
  {
    signrc = (rc > 0.0) ? 1.0 : -1.0;
    xm     = 0.5 * (x1+x2);
    ym     = 0.5 * (y1+y2);
    dx     = x2 - x1;
    dy     = y2 - y1;
    ds     = sqrt(dx*dx + dy*dy);
    s0     = rc*rc - 0.25*ds*ds;
    if (s0 < 0.0)  error_message ("Radius of curvature too small");
    else  s0 = sqrt(s0);
    xc     = xm - signrc*slt*s0*dy/ds;  /* z position of curvatuve centre */
    yc     = ym + signrc*slt*s0*dx/ds;  /* r position of curvatuve centre */
    theta1 = arctan2(y1-yc, x1-xc);  /* angle with z-axis at one end of arc */
    theta2 = arctan2(y2-yc, x2-xc);  /* angle with z-axis at another end of arc */

    if (fabs(theta2-theta1) > 1.01*param.pi)
    {
      if (theta1 < 0.0) theta1 += 2.*param.pi;
      if (theta2 < 0.0) theta2 += 2.*param.pi;
    }
    else if (fabs(theta2-theta1) >= 0.99*param.pi)
    {
      if (slt > 0.0)
      {
        if (rc > 0.0 && theta1 > 0.0) theta1 -= 2.0*param.pi;
        if (rc < 0.0 && theta1 < 0.0) theta1 += 2.0*param.pi;
      }
      if (slt < 0.0)
      {
        if (rc > 0.0 && theta1 < 0.0) theta1 += 2.0*param.pi;
        if (rc < 0.0 && theta1 > 0.0) theta1 -= 2.0*param.pi;
      }
    }
    
    theta  = theta1 + (theta2-theta1)*t;
    *px    = xc + fabs(rc)*cos(theta);
    *py    = yc + fabs(rc)*sin(theta);
  }

}


/**********************************************************************/
/**********************************************************************/


double arctan2(double y, double x)

{
  double t;

  if (y == 0.0 && x == 0.0)  t = 0.0;
  else if (y == 0.0)  t = (x > 0.0) ? 0.0 : param.pi;
       else  t = atan2(y, x);

  return t;

}


/**********************************************************************/
/**********************************************************************/


/* compact_coordinate_values for compacting coordinate values in array z[] */


void compact_coordinate_values(double z[], int ip, int jp)

{
  int i, j, k, l;

  /*  compact values from z[imm*jmm] into z[ip*jp]  */

  k = 0;
  for (j = 1; j <= jp; ++j)
  {
    l = (j-1) * arrd.imm;
    for (i = 1; i <= ip; ++i)  z[++k] = z[++l];
  }

}


/**********************************************************************/
/**********************************************************************/


/* plot_mesh_layout for plotting the mesh layout of electron source */


void plot_mesh_layout(void)

{

  read_plot_data();

  initialise_graphics();

  plot_finite_element_mesh();

  plot_electrodes_and_dielectrics();

  write_scale_value();

  write_title();
 
  emfin();

}


/**********************************************************************/
/**********************************************************************/

/* read_plot_data for reading plot data from terminal */
/* zcen = z coordintes of centre of plot              */
/* rcen = r coordinate of centre of plot              */
/* scale = scale factor                               */


void read_plot_data(void)

{
  int    key;
  double zc, rc, scale0;

  /* set recommended values of centre coordinates and scale */

  set_recommended_value(&zc, &rc, &scale0);

  /* read coordinates at centre of plot */

  if (param.units == 'u')
  {
    printf("\nEnter z-coordinate of centre of plot (in microns):\n");
    plot.zcen = 1.e-6 * get_double(1.e6*zc);

    printf("\nEnter r-coordinate of centre of plot (in microns):\n");
    plot.rcen = 1.e-6 * get_double(1.e6*rc);
  }
  else
  {
    printf("\nEnter z-coordinate of centre of plot (in mm):\n");
    plot.zcen = 1.e-3 * get_double(1.e3*zc);

    printf("\nEnter r-coordinate of centre of plot (in mm):\n");
    plot.rcen = 1.e-3 * get_double(1.e3*rc);
  }

  /* read scale value */

  printf("\nEnter plot scale:\n");
  plot.scale = get_double(scale0);

  /*  read mesh type (fine mesh or coarse mesh)  */

  printf("\nEnter F for plotting fine mesh, C for plotting coarse mesh:\n");
  
  do
  {
    key = read_key('f');
    if( key == 'f') plot.imesh = 1;
    if( key == 'c') plot.imesh = 2;
  }
  while( key != 'f' && key != 'c');

  /*  read plot types (graphics terminal or pen plotter)  */

  printf("\nDo you require screen output ? (y/n)\n");

  do
  {
    key = read_key('y');
    if( key == 'y') plot.igt = 1;
    if( key == 'n') plot.igt = 0;
  }
  while( key != 'n' && key != 'y');

  printf("\nDo you require plotter output ? (h = HPGL, p = PostScript or n = None)\n");

  do
  {
    plot.ihp = 0;
    plot.ips = 0;
    key = read_key('n');
    if( key == 'y' || key == 'h') plot.ihp = 1;
    if( key == 'p') plot.ips = 1;
  }
  while( key != 'n' && key != 'y' && key != 'h' && key != 'p');

}


/**********************************************************************/
/**********************************************************************/


/* set_recommended_value for setting the centre coordinates (zc, rc) */
/* and scale                                                         */


void set_recommended_value(double *zc, double *rc, double *scale0)

{
  int    i;
  double zmin, zmax, rmin, rmax, zscale, rscale, scale, width, height;

  /* get the mimimum and maximum values of z and r */

  zmin = coor.z[1];
  zmax = coor.z[1];
  rmin = coor.r[1];
  rmax = coor.r[1];

  for (i = 1; i <= coor.ip*coor.jp; ++i)
  {
    if (zmin > coor.z[i]) zmin = coor.z[i];
    if (zmax < coor.z[i]) zmax = coor.z[i];
    if (rmin > coor.r[i]) rmin = coor.r[i];
    if (rmax < coor.r[i]) rmax = coor.r[i];
  }

  /* set centre coordinate zc and rc */

  *zc = 0.5*(zmin+zmax);
  *rc = 0.5*(rmin+rmax);

  /* set scale value scale0 */

  width  = 0.24;
  height = 0.18;

  zscale = 0.8*width /(zmax-zmin);
  rscale = 0.8*height/(rmax-rmin);

  scale = (zscale < rscale) ? zscale : rscale;

  round_scale( &scale);

  *scale0 = scale;

}


/**********************************************************************/
/**********************************************************************/


void round_scale( double *scale)
{
  double c, factor;
  double test[] = { 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0,
                    6.0, 7.0, 8.0, 9.0, 10.0 };
  int i = 0;

  *scale = fabs(*scale);

  c = *scale;

  while (c > 10.0)  c /= 10.0;
  while (c <  1.0)  c *= 10.0;

  while (c > test[i+1]) ++i;

  factor = test[i]/c;

  *scale *= factor;
}


/**********************************************************************/
/**********************************************************************/


/* initialise_graphics for initialising the graphics software */


void initialise_graphics(void)

{
  double wscale, hscale;

  /* initialize graphics hardware */

  eminit(plot.igt, plot.ihp, plot.ips, &plot.width, &plot.height);

  /* set coordinates of plotter window */

  wscale = plot.width  / plot.scale;
  hscale = plot.height / plot.scale;
  plot.zmin = plot.zcen  -  0.5*wscale;
  plot.zmax = plot.zcen  +  0.5*wscale;
  plot.rmin = plot.rcen  -  0.5*hscale;
  plot.rmax = plot.rcen  +  0.5*hscale;

  /* set plot boundary parameter */

  boun.ya = plot.rmin+0.075*hscale;
  boun.yb = plot.rmax-0.075*hscale;

  /* set plotter window */

  emwind(plot.zmin, plot.zmax, plot.rmin, plot.rmax);

  /* draw box around plot  */

  empen(BLACK);
  plot_box(plot.zmin, plot.zmax, plot.rmin, plot.rmax);

}


/**********************************************************************/
/**********************************************************************/


/* plot_box for drawing a box around the plot */


void plot_box(double xmin, double xmax, double ymin, double ymax)

{
  emmove(xmin, ymin);
  emdraw(xmax, ymin);
  emdraw(xmax, ymax);
  emdraw(xmin, ymax);
  emdraw(xmin, ymin);

}


/**********************************************************************/
/**********************************************************************/


/* plot_finite_element_mesh for plotting whole finite element mesh layout */


void plot_finite_element_mesh(void)

{
  int i, j, m, n;

  empen (CYAN);
  if (plot.imesh == 1)  plot_mesh_lines (1, coor.jp, 1, coor.ip);
  else
  {
    for (n = 1; n <= coor.irow; ++n)
    {
      i = 2*coor.np[n] - 1;
      plot_mesh_lines(1, coor.jp, i, i);
    }

    for (m = 1; m <= coor.jcolumn; ++m)
    {
      j = 2*coor.mp[m] - 1;
      plot_mesh_lines(j, j, 1, coor.ip);
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/* plot_mesh_lines for drawing mesh lines in one block */


void plot_mesh_lines(int ja, int jb, int ia, int ib)

{
  int    i, j, m, kmax;
  double *x, *y;

  kmax = (arrd.imm > arrd.jmm) ? arrd.imm : arrd.jmm;

  x  = new_double_vector (0, kmax+1);
  y  = new_double_vector (0, kmax+1);

  /* loop in the z direction and plot the vertical lines */

  for (j = ja; j <= jb; ++j)
  {
    m = (j-1) * coor.ip;
    for (i = ia; i <= ib; ++i)
    {
      x[i] = coor.z[m+i];
      y[i] = coor.r[m+i];
    }
    plot_line(x, y, ia, ib);
  }
      
  /*  loop in the r direction and plot the horizontal lines  */

  for (i = ia; i <= ib; ++i)
  {
    for (j = ja; j <= jb; ++j)
    {
      m = (j-1) * coor.ip + i;
      x[j] = coor.z[m];
      y[j] = coor.r[m];
    }
    plot_line(x, y, ja, jb);
  }

  delete_double_vector (x, 0);
  delete_double_vector (y, 0);

}


/**********************************************************************/
/**********************************************************************/


/*  plot_line for drawing one line joining a set of points  */


void plot_line(double x[], double y[], int n1, int n2)

{
  int    n;
  double xp, yp;

  emmove (x[n1], y[n1]);

  for (n = n1+1; n <= n2; ++n)
  {
    if (y[n] < boun.ya)
    {
      if (y[n-1] >= boun.ya)
      {
        yp = boun.ya;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emdraw(xp, yp);
      }
    }
    else  if (y[n] > boun.yb)
    {
      if (y[n-1] <= boun.yb)
      {
        yp = boun.yb;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emdraw(xp, yp);
      }
    }
    else
    {
      if (y[n-1] < boun.ya)
      {
        yp = boun.ya;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emmove(xp, yp);
      }
      else  if (y[n-1] > boun.yb)
      {
        yp = boun.yb;
        xp = x[n-1] + (x[n]-x[n-1])*(yp-y[n-1])/(y[n]-y[n-1]);
        emmove(xp, yp);
      }
      else  emdraw(x[n], y[n]);
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/* plot_electrodes_and_dielectrics for plotting the configuration */
/* of electrodes (and dielectrics)                                */


void plot_electrodes_and_dielectrics(void)

{
  int    nvalues, n, ja, jb, ia, ib, ne = 0, nd = 0;
  double value[50];

  /* read positions of electrodes and dielectrics */

  do
  {
    nvalues = read_line(dat_file, value);

    if (nvalues != 0)
    {
      ++ne;
      ja = (int)value[1];
      jb = (int)value[2];
      ia = (int)value[3];
      ib = (int)value[4];
      if (ne <= MMAX)
      {
        plot.jae[ne] = ja + ja - 1;
        plot.jbe[ne] = jb + jb - 1;
        plot.iae[ne] = ia + ia - 1;
        plot.ibe[ne] = ib + ib - 1;
      }
      else  error_message ("Too many electrode blocks");
    }
    else break;

  } while (1);

  do
  {
    nvalues = read_line(dat_file, value);

    if (nvalues != 0)
    {
      ++nd;
      ja = (int)value[1];
      jb = (int)value[2];
      ia = (int)value[3];
      ib = (int)value[4];
      if (nd <= MMAX)
      {
        plot.jad[nd] = ja + ja - 1;
        plot.jbd[nd] = jb + jb - 1;
        plot.iad[nd] = ia + ia - 1;
        plot.ibd[nd] = ib + ib - 1;
      }
      else  error_message ("Too many dieletric blocks");
    }
    else break;

  } while (1);


  /* plot dielectrics */

  empen(THICK_RED);

  for (n = 1; n <= nd; ++n)
  {
    plot_mesh_lines (plot.jad[n], plot.jad[n], plot.iad[n], plot.ibd[n]);
    plot_mesh_lines (plot.jad[n], plot.jbd[n], plot.ibd[n], plot.ibd[n]);
    plot_mesh_lines (plot.jbd[n], plot.jbd[n], plot.iad[n], plot.ibd[n]);
    plot_mesh_lines (plot.jad[n], plot.jbd[n], plot.iad[n], plot.iad[n]);
  }

  /* plot electrodes */

  empen(THICK_BLACK);

  for (n = 1; n <= ne; ++n)
  {
    plot_mesh_lines (plot.jae[n], plot.jae[n], plot.iae[n], plot.ibe[n]);
    plot_mesh_lines (plot.jae[n], plot.jbe[n], plot.ibe[n], plot.ibe[n]);
    plot_mesh_lines (plot.jbe[n], plot.jbe[n], plot.iae[n], plot.ibe[n]);
    plot_mesh_lines (plot.jae[n], plot.jbe[n], plot.iae[n], plot.iae[n]);
  }

}


/**********************************************************************/
/**********************************************************************/


/* write_scale_value for writing scale value on plot */


void write_scale_value(void)

{
  char   c[20];
  double wscale, hscale, x1, x2, y1, y2, svalue0, svalue, swidth;
  int    icol, irow;

  /*  set the coordinates for scale bar  */

  swidth  = 0.2;
  svalue0 = 1000.*swidth*plot.width/plot.scale;
  svalue  = real_close_to_a_factor_of_integer (svalue0);
  swidth  = svalue*plot.scale/(1000.*plot.width);

  wscale = plot.width /plot.scale;
  hscale = plot.height/plot.scale;
  x1 = plot.zcen + 0.5*swidth*wscale;
  x2 = plot.zcen - 0.5*swidth*wscale;
  y1 = plot.rmin + 0.01*hscale;
  y2 = plot.rmin + 0.03*hscale;

  /*  plot scale bar  */

  empen (BLACK);
  emmove (x1, y2);
  emdraw (x1, y1);
  emdraw (x2, y1);
  emdraw (x2, y2);

  /*  set scale value in a string c  */

  if (param.units == 'u')
  {
    svalue = 1.e6*swidth*plot.width/plot.scale;
    sprintf(c, "%8.3f um", svalue);
  }
  else
  {
    svalue = 1.e3*swidth*plot.width/plot.scale;
    sprintf(c, "%8.3f mm", svalue);
  }

  /*  plot scale value  */

  icol = 41 - strlen(c)/2;
  irow = 2;

  emtext (icol, irow, c);
  
}


/**********************************************************************/
/**********************************************************************/


/* real_close_to_a_factor_of_integer for setting a real value */
/* which is close to a factor of an integer                   */


double real_close_to_a_factor_of_integer(double x)

{
  double value, x0, s, xl;
  int    lx;

  /* check if x is in the range between 1 and 10 */

  x0 = x;
  s  = 1.0;
  do
  {
    if (x0 >= 1.0 && x0 <= 10.0) break;
    if (x0 < 1.0)
    {
      x0 = 10.0*x0;
      s  = 0.1 *s;
    }

    if (x0 > 10.0)
    {
      x0 = 0.1 *x0;
      s  = 10.0*s;
    }
  } while (1);

  lx = (int)x0;
  xl = (double)lx;

  if (x0 <= xl+0.25)  value = xl * s;
  else if (x0 < xl+0.75)  value = (xl+0.5) * s;
       else  value = (xl+1.0) * s;

  return value;

}
    

/**********************************************************************/
/**********************************************************************/


/* write_title for writing title on plot */


void write_title(void)

{
  int icol, irow;

  empen(BLACK);

  /* calculate starting position for writing out title */

  icol = 41 - strlen(title.title)/2;
  irow = 39;

  /* write title on plot */

  emtext (icol, irow, title.title);

}


/**********************************************************************/
/**********************************************************************/


int read_key (int old_value)

{
  /* returns ASCII value of the first letter entered from keyboard */

  char line[102];
  char response;
  int  key, max = 100;
  int  not_empty;

  fflush(NULL);

  printf("Enter a letter or press ENTER to accept %c:  ", old_value);

  not_empty = getline(line, max) - 1;

  if(not_empty)
  {
    sscanf(line,"%c",&response);
    key = tolower((int)response);
  }
  else  key = old_value;

  return key;

}


/**********************************************************************/
/**********************************************************************/


int getline(char *line, int max)

{
  /* gets a line of input from the keyboard */

  if(fgets(line,max,stdin) == NULL)  return 0;
    else  return strlen(line);

}


/**********************************************************************/
/**********************************************************************/


/* get a double number from the keyboard                         */
/* print the existing value and returns this if ENTER is pressed */

double get_double(double old_value)

{
  double x;
  int    valid, i = 0, max = 100;
  char   line[102];
  int    not_empty;

  fflush(NULL);

  do
  {
    printf("Enter a number or press ENTER to accept %lg:  ", old_value);

    not_empty = getline(line, max) - 1;

    if (not_empty)
    {
      valid = sscanf(line,"%lg",&x);
      if (++i > 4)
      {
        printf("\n\nERROR: expecting a double number as input, try again\n\n");
        i = 0;
      }
    }
    else  return(old_value);
  } while (valid != 1);

  return x;

}
