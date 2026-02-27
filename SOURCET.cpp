//         *******************************************************
//         *                                                     *
//         *                       SOURCE                        *
//         *                                                     *
//         *                     Version 2.0                     *
//         *                                                     *
//         * For Analyzing and Designing Electron or Ion Sources *
//         *                                                     *
//         *  Copyright (c) Munro's Electron Beam Software Ltd   *
//         *                                                     *
//         *                     April  2002                     *
//         *                                                     *
//         *******************************************************


// ======================================================================


//                              Program SOURCET

//        For computing the trajectories in electron or ion source
//               (where the magnetic lens can be included)

// ======================================================================


/**********************************************************************/
/**********************************************************************/


               /* include files */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <ctype.h>


/**********************************************************************/
/**********************************************************************/


            /* global array dimensions */

#define  NPTS      9 /* number of points in an element           */
#define  NPDS     16 /* number of derivatives in an element      */
#define  NCAT     20 /* maximum permitted number of cathode regions */
#define  NT       10 /* maximum permitted number of emission regions */


/**********************************************************************/
/**********************************************************************/


             /* global structures */

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct array_dimensions
{
  int imax,  jmax,  imm,  jmm,  ijm,  ijmm;
  int imaxl, jmaxl, jmaxl0, imml, jmml, ijml, ijmml, jmaxb;
  int lmax;
}
arrd;

struct title_data
{
  char titlee[133], titlem[133], keywords[48][26], keyword1[9][21];
  char roote[31], rootm[31];
}
title;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct parameters_data
{
  char    root[31];
  int     m, el;
  char    ion, lmis, units;
  int     kt;
  double  eta, eps0, dt, *arc, mion, eion;
  int     it[NCAT+1][3], num;
}
param;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct constants_data
{
  double  e, m, pi, mu0;
}
constant;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct mesh_data
{
  double *z, *r, *rcz, *rcr;
}
mesh;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct mag_lens_mesh_data
{
  double *z, *r, *rcz, *rcr;
}
meshl;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct electrostatic_gun_data
{
  double  *z, *r, *v, *vrel, *rcc;
  int     il, jl, ip, jp, jelax;
  int     iq, jq, *iqi, *jqi;
  double  sl, uq, vq;

  double  *amap, *bmap, *duv;
  double  ez, er, ezz, err, ezr, vi, vcat;
  char    *fflag;
  int     *iflag, iele;

  double rshift;
}
ele;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct magnetic_lens_data
{
  int     nsym, ksv, iaxb;
  double  *z, *r, *v;
  double  *z0, *b0, *zax, *b, *b1, *b2, *b3;
  int     il, jl, ip, jp, jl0, jp0, jmaxb;
  int     iq, jq, *iqi, *jqi;
  double  sl, uq, vq;

  double  *amap, *bmap, *duv;
  double  ez, er, ezz, err, ezr, vi;
  int     *iflag, imag;
  char    *fflag;
  double  zml, at, ani;
}
mag;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct mapping_data
{
  double a0, a1, a2, a3, a4, a5, a6, a7, a8;
  double b0, b1, b2, b3, b4, b5, b6, b7, b8;
}
map;

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

struct ray_data
{
  double  *sint, *uq0, *vq0, *energy, *anglex, *angley;
  double  *sem, dsem[NT+1];
  double  *xqi, *yqi, *zqi, *xdi, *ydi, *zdi, *dv;
  double  *xqf, *yqf, *zqf, *xdf, *ydf, *zdf;
  double  zenergy, *xet, *yet, *xef, *yef, *zef, *energyt;
  double  alpha, phi, *zct, *rct;
  double  arcmin[NT+1], arcmax[NT+1], eitmin, eitmax, de, alitmin, alitmax, dal,
          phitmin, phitmax, dph;
  double  zexread, zexit, zenread, zent, zrint[3];
  double  zq, rq, xq, yq, thq, zdotq, xdotq, ydotq, rp;
  double  z2, x2, y2, z3, x3, y3, t0;
  double  *vc, *vci, *hc;
  int     nt, nti, lti[NT+1], ne, nal, nph, lexit, *nq0, itstep, recl, nstep;
  int     ihit, init, ienergy;
}
ray;


/**********************************************************************/
/**********************************************************************/


               /* global file pointers */

FILE*  dat_file;
FILE*  pot_file;
FILE*  ics_file;
FILE*  res_file;
FILE*  ray_file;
FILE*  gres_file;
FILE*  mldat_file;
FILE*  mlaxb_file;
FILE*  mlpot_file;


/**********************************************************************/
/**********************************************************************/


               /* function prototypes */


/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

void read_data(int argc, char *argv[]);
void write_heading(void);
void open_source_files(int argc, char *argv[]);
FILE* open_one_file(char *root, char *extension, char *mode);
void set_physical_constants(void);
void set_default_parameters(void);
void set_keywords (void);
void check_spelling_of_keywords (void);
void reset_ctest (char ctest[], char ctest0[], int k);
int  check_keywords (char ctest[], int it1, int it2);
void read_electrostatic_lens(void);
void set_keyword1 (void);
void check_spelling_of_keyword1 (void);
int  check_keyword1 (char ctest[], int it1, int it2);
void read_source_and_ml_data(void);
void read_electrostatic_source_data(void);
void set_source_array_dimensions(void);
int  find_line(FILE *fp, char key_word[31], char line[],
     int *line_number, int *it);
int read_line(FILE *unit, double value[]);
void error_message(char s[]);
void allocate_source_memory(void);
int  *new_int_vector( int nl, int nh);
double *new_double_vector( int nl, int nh);
char *new_char_vector( int nl, int nh);
void delete_int_vector( int *p, int nl);
void delete_double_vector( double *p, int nl);
void delete_char_vector( char *p, int nl);
void read_number_of_initial_points(void);
void read_minimum_initial_arc_length(void);
void read_maximum_initial_arc_length(void);
void read_initial_energies(void);
void read_polar_angles(void);
void read_azimuth_angles(void);
void read_source_title(void);
void read_gas_ion_emission(void);
void read_units(void);
void read_cathode_data(void);
void read_liquid_metal_ion_emission(void);
void read_magnetic_lens(void);
void read_relativity(void);
void read_exit_plane(void);
void read_entrance_plane(void);
void read_time_step_factor(void);
void read_output_energy_plane(void);
void read_source_mesh_data(void);
void read_one_table_data(double aux[], int m[], int n[],
     int *ncolumn, int *nrow, FILE *unit, int imax, int jmax);
void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
     int ncolumn, int nrow, int ncolumn2, int nrow2);
void set_source_z_and_r_coordinates(int m[], int n[], int i, int j, int nrow);
double set_curvature_centre (int i, double rc);
void set_mesh_point_coordinates (double z[], double r[], double za, double ra,
     double zb, double rb, double zc, double rc, double zd, double rd,
     double rcl, double rcr, double rct, double rcb, double rc1, double rc2,
     double ax, int ja, int jb, int ia, int ib, int imm);
void straight_line_or_circle_arc(double *px, double *py, double x1, double y1,
     double x2, double y2, double rc, double t, double slt);
double arctan2(double y, double x);
void compact_coordinate_values(double z[], int ip, int jp, int imm);
void shift_r_coordinates(void);
void read_electrode_data(void);
void set_flags_inside_or_adjacent_to_material(int ja, int jb,
     int ia, int ib, int il, int jl, int iflag[]);
void read_source_potentials(void);
void read_magnetic_lens_data(void);
void open_mag_lens_files(void);
void set_mag_lens_array_dimensions(void);
void allocate_mag_lens_memory(void);
void read_magnetic_lens_title(void);
void read_axial_magnetic_fields(void);
void calculate_derivatives(double z[], double b[], int n, double b1[]);
void calculate_cubic_spline_coefficients (double x[], double y[],
     int n, double s[], double a[], double d[]);
void interpolate_flux_densities (double z0[], double b0[],
     int n0, double z[], double b[], int n);
void read_magnetic_lens_mesh_data(void);
void set_mag_lens_z_and_r_coordinates(int m[], int n[], int i, int j);
void read_polepiece_data(void);
void read_magnetic_potentials(void);
void set_source_and_ml_mapping_coefficients(void);
void set_mapping_coefficients_array(double z[], double r[],
     double amap[], double bmap[], int il, int jl);
void initialise_variables(void);
void read_initial_conditions_for_el(void);
void compute_initial_ray_coordinates (void);
void set_ray_position_in_el (double *z0, double *x0, double *y0,
     int *iq, int *jq);
void compute_initial_parameters (double z[], double r[],
     double am[], double bm[], double *z0, double *x0,
     double *y0, int *iq, int *jq, int ip, int jp);
int  set_intersection_point (double *zi, double *xi, double *yi,
     double tal, double cph, double sph, double z1, double r1,
     double z2, double r2);
void set_potential_vrel(void);

void compute_trajectories(void);
void set_initial_trajectory_conditions(void);
void set_arc_length_array(void);
void set_cumulative_lengths_on_cathode(void);
double calculate_line_length (double x1, double y1, double x2, double y2);
void compute_trajectories_using_rk_method(void);
void set_initial_conditions_of_one_trajectory(int n);
void set_mapping_coefficients_for_one_element(double amap[], double bmap[],
     int i, int j, int il);
int  compute_field_components(double v[], double duv[], double amap[],
     double bmap[], int iflag[], char fflag[], double *sl, double *uq,
     double *vq, int iq, int jq, int il, double coef);
void transfer_z_and_r_to_u_and_v(double *uq, double *vq);
void set_potential_derivatives_to_u_v(double duv[], double v[], double amap[],
     double bmap[], int iflag[], char fflag[], int iq, int jq, int il);
void compute_cross_term_derivatives(double uvc[], double v[], int k, int il);
void compute_derivatives_at_vertices(double uvv[], double uvc[], double v[],
     double amap[], double bmap[], int k, int iq, int jq, int il,
     int lo0, int lo1, int lo2, int lo3, int lo4);
void set_derivatives_of_z_r_to_u_v(double a[], double u, double v);
void set_elements_of_inverse_array(double ai[], double a[]);
void multiply_matrices_a_and_ai(double a[], double ai[], double p[]);
void solve_full_matrix_equation(double a[], double b[], int ll);
void compute_derivatives_at_middle_nodes(double uvm[], double uvv[],
     double uvc[], double v[], double amap[], double bmap[], int k,
     int iq, int jq, int il, int lo0, int lo1, int lo2, int lo3, int lo4);
void compute_potential_and_field(double *vi, double *ez, double *er,
     double *ezz, double *err, double *ezr, double v[], double amap[],
     double bmap[], double duv[], double uq, double vq, double coef,
     int iq, int jq, int il);
void set_shape_function_and_derivatives(double an[], double an1[],
     double an2[], double x);
double compute_potential_derivatives(double au[], double av[], double vx[]);
void compute_one_trajectory_by_rk_method(double veli, int n);
void compute_electrostatic_and_magnetic_fields(double veli);
void compute_electrostatic_field_components(double veli, int *ihite);
int  check_point_inside_mesh(double z[], double r[], int ip, int jp);
void compute_magnetic_field_components(int *ihitm);
void set_acceleration_components(void);
void direct_access_write(FILE *fp, int recno, int recl, double a[],
     int is, int ie);
void write_out_computed_trajectories(void);


/**********************************************************************/
/**********************************************************************/


              /* main function */

int main(int argc, char *argv[])

{
  read_data(argc, argv);

  compute_trajectories();

  return(0);

}


/**********************************************************************/
/**********************************************************************/


             /* Step 1 - Read the Data */


void read_data(int argc, char *argv[])

{
  write_heading();

  open_source_files(argc, argv);

  set_physical_constants();

  set_keywords ();

  check_spelling_of_keywords ();

  set_default_parameters();

  read_electrostatic_lens();

  read_source_and_ml_data();

  set_source_and_ml_mapping_coefficients();

  initialise_variables();

  if (param.el)  read_initial_conditions_for_el();

  set_potential_vrel ();

}


/**********************************************************************/
/**********************************************************************/


void write_heading(void)

{
  printf("\n\n");

  printf( "     ******************************************************************\n");
  printf( "     *                                                                *\n");
  printf( "     *                          SOURCE V2.0                           *\n");
  printf( "     *                                                                *\n");
  printf( "     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf( "     *                                                                *\n");
  printf( "     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *\n");
  printf( "     *                                                                *\n");
  printf( "     ******************************************************************\n");

  printf("\n\n");

  printf("  Program SOURCET   For Computing Trajectories\n");
  printf("  ---------------   --------------------------\n");
  printf("                    in Electron or Ion Sources\n");
  printf("                    --------------------------\n");

  printf("\n\n");

}


/**********************************************************************/
/**********************************************************************/


void open_source_files(int argc, char *argv[])

{

  if (argc > 1)
    strcpy (param.root, argv[1]);
  else
  {
    printf ("\nEnter Electron Source (or Lens) Root Filename:   ");
    gets(param.root);
  }

  printf("\nOpening files:\n");

  dat_file = open_one_file (param.root, "dat", "r");
  pot_file = open_one_file (param.root, "pot", "r");
  res_file = open_one_file (param.root, "res", "w");
  ray_file = open_one_file (param.root, "ray", "wb+");

  /* set the default name of title as root filename */

  strcpy (title.titlee, param.root);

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
    return(0);
  }

}


/**********************************************************************/
/**********************************************************************/


void set_physical_constants(void)

{
  constant.e    = 1.6021892e-19;          /* electron charge */
  constant.m    = 9.109534e-31;           /* electron mass   */
  constant.pi   = 4.0*atan(1.0);          /* 3.1415926 */
  constant.mu0  = 4.e-7*constant.pi;      /* permeability in free space */

}


/**********************************************************************/
/**********************************************************************/


void set_default_parameters(void)

{
  double c;

  c           = 2.99792458e8;           /* speed of light (m/sec) */

  param.eta   = constant.e/constant.m;  /* charge / mass of electron */
  param.eps0  = param.eta/(2.0*c*c);    /* relativistic correction constant */

  param.el    = 0;      /* integer specifying a source (= 0) */
  param.m     = 0;      /* integer specifying mag-lens (0 = none) */
  mag.zml     = 0.0;    /* displacement of mag lens */
  mag.at      = 0.0;    /* excitation of mag lens   */
  mag.iaxb    = 0;      /* axial magnetic flux densities (0 = off) */

  param.ion   = 'n';    /* char specifying ion emission ('n' = none) */
  param.lmis  = 'n';    /* char specifying liquid metal ion emesion ('n' = none) */
  param.units = 'm';    /* char specifying basic units ('m'=mm 'u'=micron) */
  param.eion   = 1.0;     /* charge of liquid metal ion = 1 */
  param.mion   = 56.0;     /* mass of liquid metal ion = 56 */

  ray.lti[1]  = 1;      /* number of trajectories */
  ray.arcmin[1] = 0.0;  /* initial minimum radius of trajectories */
  ray.arcmax[1] = 0.0;  /* initial maximum radius of trajectories */
  ray.eitmin  = 0.0;    /* initial minimum energy */
  ray.eitmax  = 0.0;    /* initial maximum energy */
  ray.de      = 0.0;    /* initial energy increment */
  ray.alitmin = 0.0;    /* initial minimum angle in x */
  ray.alitmax = 0.0;    /* initial maximum angle in x */
  ray.dal     = 0.0;    /* initial energy increment in x */
  ray.phitmin = 0.0;    /* initial minimum angle in y */
  ray.phitmax = 0.0;    /* initial maximum angle in y */
  ray.dph     = 0.0;    /* initial energy increment in y */
  param.dt    = 0.33;   /* time step control step */

  param.kt    = 40;     /* number of intervals in one element on cathode */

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


/**********************************************************************/
/**********************************************************************/


/* read_electrostatic_lens for reading if this is a source or a lens */

void read_electrostatic_lens(void)

{
  int  it, ifound, istart, iend, length, i, i1;
  char line[133];
  int  line_number = 0;

  /* find a line starting with "electrostatic lens" */

  ifound = find_line(dat_file, "electrostatic lens", line, &line_number, &it);

  if (ifound)
  {
    param.el = 1;

    length = strlen(line);
    for (i = 1; i <= length; ++i)
    if (isalpha(line[i]))
    {
      i1 = i + 18;
      break;
    }

    if (length > i1 + 1)
    {
      for (i = length; i > i1; --i)
      {
        iend = i;
        if (isalpha(line[i]) || isdigit(line[i])) break;
      }

      for (i = iend; i > i1; --i)
      {
        istart = i;
        if (isspace(line[i]))
        {
          ++istart;
          break;
        }
      }
      strcpy (title.roote, line+istart);
      title.roote[iend-istart+1] = '\0';
    }
    else
    {
      printf ("\nEnter Root Filename of Previous Source or Lens:   ");
      gets(title.roote);
    }

    printf("\nOpening files:\n\n");
    gres_file = open_one_file (title.roote, "res", "r");
  }
  else
  {
    printf("\n");
    ics_file = open_one_file (param.root, "ics", "r");

    set_keyword1 ();

    check_spelling_of_keyword1 ();

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


void set_keyword1 (void)

{
  strcpy( title.keyword1[1],  "minimum arc length");
  strcpy( title.keyword1[2],  "maximum arc length");
  strcpy( title.keyword1[3],  "number of points");
  strcpy( title.keyword1[4],  "energies");
  strcpy( title.keyword1[5],  "polar angles");
  strcpy( title.keyword1[6],  "azimuth angles");
  strcpy( title.keyword1[7],  "time step factor");
  strcpy( title.keyword1[8],  "output energy plane");

}


/**********************************************************************/
/**********************************************************************/


void check_spelling_of_keyword1 (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while (fgets (ctest0, 132, ics_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keyword1 (ctest, 1, 8);

    if (strlen(ctest) == 0) continue;
    if (ctest[0] == '/' && ctest[1] == '/')  continue;
    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .ics file\n",line);
      exit(1);
    }
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


int check_keyword1 (char ctest[], int it1, int it2)

{
  int  i, k = 0, length;

  for (i = 0; i < 132; ++i)  ctest[i] = (char)tolower ((int)ctest[i]);

  /* loop for each keyword */

  for (i = it1; i <= it2; ++i)
  {
    length = strlen(title.keyword1[i]);
    if (!strncmp(ctest, title.keyword1[i], length))
    {
      k = i;
      break;
    }
  }

  return k;

}


/**********************************************************************/
/**********************************************************************/


void read_source_and_ml_data(void)

{
  int jmax;

  read_electrostatic_source_data();

  read_magnetic_lens_data();

  /*  set initial step number ray.nstep */

  jmax  = (param.m && mag.iaxb == 0) ? ele.jl+mag.jl : ele.jl;
  ray.nstep = (int)(10./param.dt)*jmax;

}


/**********************************************************************/
/**********************************************************************/


void read_electrostatic_source_data(void)

{
  set_source_array_dimensions();

  allocate_source_memory();

  printf("\nReading Data\n");

  read_source_title();

  read_units();

  read_cathode_data();

  read_gas_ion_emission();

  read_liquid_metal_ion_emission();

  read_magnetic_lens();

  read_relativity();

  read_exit_plane();

  read_entrance_plane();

  if (param.el == 0)
  {
    read_time_step_factor();
    read_output_energy_plane();
  }

  read_source_mesh_data();

  read_electrode_data();

  read_source_potentials();

}


/*********************************************************************/
/*********************************************************************/


/* set_source_array_dimensions for setting the array dimensions */
/* from input data file dat_file                                */

void set_source_array_dimensions(void)

{
  int    nvalues, i, line_number = 0;
  double value[250];
  int    it, ifound;
  char   line[133];

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &line_number, &it);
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
  arrd.ijm  = arrd.imax * arrd.jmax; /* maximum total mesh line number */
  arrd.ijmm = arrd.imm * arrd.jmm;   /* maximum total mesh point number */

  /*  set lmax for number of trajectories */

  if (param.el == 0)
  {
    read_number_of_initial_points();

    read_initial_energies();

    read_polar_angles();

    read_azimuth_angles();

    /* set ray.ne  = number of initial energies */
    /*     ray.nal = number of initial angles   */

    ray.ne  = (ray.de  == 0.0) ? 1 : 1+(int)((ray.eitmax-ray.eitmin)/ray.de);
    ray.nal = (ray.dal == 0.0) ? 1 : 1+(int)((ray.alitmax-ray.alitmin)/ray.dal);
    ray.nph = (ray.dph == 0.0) ? 1 : 1+(int)((ray.phitmax-ray.phitmin)/ray.dph);

    arrd.lmax = 0;
    for (i = 1; i <= ray.nt; ++i)
    arrd.lmax += (ray.lti[i]+1)*ray.ne*ray.nal*ray.nph;

  }
  else
  {
    for (i = 1; i <= 15; ++i)  read_line(gres_file, value);

    arrd.lmax = 0;
    do
    {
      nvalues = read_line(gres_file, value);
      if (nvalues != 0)  ++arrd.lmax;
      else   break;
    }
    while (1);

    rewind (gres_file);

  }

}


/**********************************************************************/
/**********************************************************************/


int find_line(FILE *fp, char key_word[31], char line[], int *line_number, int *it)

{
  int  i, ifound = 0, length, ispace = 0;
  char word[133];

  length = strlen(key_word);

  if (length > 30)  error_message ("key word too long");
  else  *it = length;

  while (fgets (line, 132, fp) != NULL)
  {
    *line_number += 1;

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

  if (ifound)  return (1);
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


/* allocate_source_memory for allocating memory dynamically for source arrays */

void allocate_source_memory(void)

{

  printf ("\nAllocating memory for arrays\n");

  /* arrays related to the electrostatic source */

  mesh.z   = new_double_vector (0, arrd.ijm+1);
  mesh.r   = new_double_vector (0, arrd.ijm+1);
  mesh.rcz = new_double_vector (0, arrd.ijm+1);
  mesh.rcr = new_double_vector (0, arrd.ijm+1);

  ele.z    = new_double_vector (0, arrd.ijmm+1);
  ele.r    = new_double_vector (0, arrd.ijmm+1);
  ele.v    = new_double_vector (0, arrd.ijmm+1);
  ele.vrel = new_double_vector (0, arrd.ijmm+1);
  ele.rcc  = new_double_vector (0, arrd.imm+1);

  ele.amap = new_double_vector (0, arrd.ijm*NPTS+1);
  ele.bmap = new_double_vector (0, arrd.ijm*NPTS+1);
  ele.duv  = new_double_vector (0, arrd.ijm*NPDS+1);

  ele.fflag = new_char_vector (0, arrd.ijm+1);
  ele.iflag = new_int_vector (0, arrd.ijm+1);

  ele.iqi   = new_int_vector (0, arrd.lmax+1);
  ele.jqi   = new_int_vector (0, arrd.lmax+1);

  /* arrays related to the trajectories */

  ray.xqi   = new_double_vector (0, arrd.lmax+1);
  ray.yqi   = new_double_vector (0, arrd.lmax+1);
  ray.zqi   = new_double_vector (0, arrd.lmax+1);
  ray.xdi   = new_double_vector (0, arrd.lmax+1);
  ray.ydi   = new_double_vector (0, arrd.lmax+1);
  ray.zdi   = new_double_vector (0, arrd.lmax+1);
  ray.dv    = new_double_vector (0, arrd.lmax+1);

  ray.xqf   = new_double_vector (0, arrd.lmax+1);
  ray.yqf   = new_double_vector (0, arrd.lmax+1);
  ray.zqf   = new_double_vector (0, arrd.lmax+1);
  ray.xdf   = new_double_vector (0, arrd.lmax+1);
  ray.ydf   = new_double_vector (0, arrd.lmax+1);
  ray.zdf   = new_double_vector (0, arrd.lmax+1);

  ray.xet   = new_double_vector (0, arrd.lmax+1);
  ray.yet   = new_double_vector (0, arrd.lmax+1);
  ray.xef   = new_double_vector (0, arrd.lmax+1);
  ray.yef   = new_double_vector (0, arrd.lmax+1);
  ray.zef   = new_double_vector (0, arrd.lmax+1);
  ray.energyt = new_double_vector (0, arrd.lmax+1);

  ray.zct   = new_double_vector (0, arrd.lmax+1);
  ray.rct   = new_double_vector (0, arrd.lmax+1);

  ray.sint   = new_double_vector (0, arrd.lmax+1);
  ray.uq0    = new_double_vector (0, arrd.lmax+1);
  ray.vq0    = new_double_vector (0, arrd.lmax+1);
  ray.energy = new_double_vector (0, arrd.lmax+1);
  ray.anglex = new_double_vector (0, arrd.lmax+1);
  ray.angley = new_double_vector (0, arrd.lmax+1);
  ray.nq0    = new_int_vector (0, arrd.lmax+1);

  ray.sem    = new_double_vector (0, arrd.imm+1);

  param.arc  = new_double_vector (0, param.kt*arrd.imm+1);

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


/*********************************************************************/
/*********************************************************************/


char *new_char_vector( int nl, int nh)
{
  char *p;

  p = (char *)malloc( (nh-nl+1)*sizeof(char) );
  if (p == NULL)
  {
    printf("Out of memory while setting new char vector\n");
    exit(1);
  }

  return p-nl;
}


/*********************************************************************/
/*********************************************************************/


void delete_char_vector( char *p, int nl)
{
  free( (void *)(p+nl) );
}


/**********************************************************************/
/**********************************************************************/


/* read_number_of_initial_points for reading number of points */
/* for initial trajectories to be plotted                     */

void read_number_of_initial_points(void)

{
  int    i, i1, nread, nindex;
  char   ctest0[133], ctest[133];
  int    nvalues;
  double value[5];

  /* initialise ray.nt = 0 */

  ray.nt = 0;

  /* find a line starting with "number of points" on ics_file */

  while (fgets (ctest0, 132, ics_file) != NULL)
  {
    reset_ctest (ctest, ctest0, 132);
    if (strlen(ctest) == 0) continue;
    if (check_keyword1 (ctest, 1, 2))  continue;
    if (check_keyword1 (ctest, 4, 7))  continue;
    if (check_keyword1 (ctest, 3, 3))
    {
      ++ray.nt;
      nindex = 0;
      nvalues = 0;
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (ctest+16+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
      if (nvalues != 1)
        error_message("NUMBER OF POINTS should be specified by one value");

      ray.lti[ray.nt] = (int)value[1];
    }
  }

  if (ray.nt > NT)
    error_message("Number or ray starting regions too large");

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_initial_energies for reading range of initial energies */

void read_initial_energies(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[5];

  /* find a line starting with "energies" */

  ifound = find_line(ics_file, "energies", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 3; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 3)
    error_message("ENERGIES should be specified by three parameters");

    ray.eitmin = (double)value[1];
    ray.eitmax = (double)value[2];
    ray.de     = (double)value[3];
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_polar_angles for reading range of initial angle in x direction */

void read_polar_angles(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[5];

  /* find a line starting with "polar angles" */

  ifound = find_line(ics_file, "polar angles", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 3; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 3)
    error_message("POLAR ANGLES should be specified by three parameters");

    ray.alitmin = (double)value[1];
    ray.alitmax = (double)value[2];
    ray.dal     = (double)value[3];
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_azimuth_angles for reading range of initial angle in y direction */

void read_azimuth_angles(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[5];

  /* find a line starting with "azimuth angles" */

  ifound = find_line(ics_file, "azimuth angles", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 3; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 3)
    error_message("AZIMUTH ANGLES should be specified by three parameters");

    ray.phitmin = (double)value[1];
    ray.phitmax = (double)value[2];
    ray.dph     = (double)value[3];
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


void read_source_title(void)

{
  int  i, i1, it, ifound, length;
  char line[133];
  int  line_number = 0;

  /* find a line starting with "title" */

  ifound = find_line(dat_file, "title", line, &line_number, &it);

  if (ifound)
  {
    length = strlen(line);

    /* fing first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    title.titlee[i-i1] = line[i];
    title.titlee[length-i1+1] = '\n';
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_units for reading the basic units is millimetres or microns */

void read_units(void)

{
  int  i, i1, it, ifound, ifound1 = 0, length;
  char line[133], term[8];
  int  line_number = 0;

  /* find a line starting with "units" */

  ifound = find_line(dat_file, "units", line, &line_number, &it);
  if (ifound == 0)
  {
    rewind (dat_file);
    ifound1 = find_line(dat_file, "unit", line, &line_number, &it);
  }

  if (ifound || ifound1)
  {
    length = strlen(line);

    /* find first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    if (strncmp(term, "mm", 2) == 0)  param.units = 'm';
    else if (strncmp(term, "micron", 6) == 0)  param.units = 'u';
    else error_message ("UNITS can only be specifies as mm or microns");

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


void read_cathode_data(void)

{
  int    i, i1, it, it0, ifound, ifound0,  nindex0, nread;
  int    num = 0, ln0, l, l0 = 1, ic0, n, nvalues, line_number = 0,
         ic1[NCAT+1], ic2[NCAT+1], icx[NCAT+1], n0[NCAT+1];
  char   line[133];
  double value[50];

  /* find a line starting with "cathode" */

  ifound = find_line(dat_file, "cathode", line, &line_number, &it);

  if (ifound)
  {
    do
    {

      /* find a line starting with "region"                              */

      ifound0 = find_line(dat_file, "region", line, &line_number, &it0);

      nindex0 = 0;
      nvalues = 0;
      if (ifound0)
      {
        ++num;
        if (num > NCAT) error_message("Too many cathode regions");

        ln0 = line_number;

        if (num == 1)
        {
          ic1[1] = 1;
          ic2[1] = arrd.imax;
        }

        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf (line+it0+nindex0, "%lg%n", &value[i], &i1);
          if (nread < 1) break;
          nindex0 += i1;
          ++nvalues;
        }

        if (nvalues == 2)
        {
          ic1[num] = (int)value[1];
          ic2[num] = (int)value[2];
        }

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;
      }
    }
    while (ifound0);
  }

  /* when num > 0, rearrange the region according to the mesh number order */

  if (num > 0)
  {
    param.num = num;

    for (n = 1; n <= num; ++n) icx[n] = ic2[n];

    for (n = 1; n <= num; ++n)
    {
      ic0 = 0;
      for (l = 1; l <= num; ++l)
      if (ic0 < icx[l])
      {
        ic0  = icx[l];
        l0 = l;
      }

      n0[n]  = l0;
      icx[l0] = 0;
    }

    for (n = 1; n <= num; ++n)
    {
      param.it[n][1] = ic1[n0[n]];
      param.it[n][2] = ic2[n0[n]];
    }
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_gas_ion_emission for reading the parameters of gas ion emission */

void read_gas_ion_emission(void)

{
  int    i, i1, it, ifound0, ifound1 = 0, nread, nindex;
  char   line[133];
  int    line_number = 0, nvalues;
  double value[5], c;

  /* find a line starting with "gas ion emission" */

  ifound0 = find_line(dat_file, "gas ion emission", line, &line_number, &it);

  if (ifound0 == 0)
  {
    rewind (dat_file);
    ifound1 = find_line(dat_file, "ion emission", line, &line_number, &it);
  }

  if (ifound0 || ifound1)
  {
    if (param.el) error_message
    ("Gas Ion Emission parameters cannot be specified in Electrostatic Lens System");

    nvalues = 0;
    nindex  = 0;
    for (i = 1; i <= 4; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 4)
    error_message("GAS ION EMISSION should be specified by 4 parameters");

    param.ion  = 'y';
    constant.e *= value[1];
    constant.m *= 1836.0 * value[2];
    c          = 2.99792458e8;
    param.eta  = constant.e / constant.m;
    param.eps0 = param.eta / (2.0*c*c);
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_liquid_metal_ion_emission for reading the parameters of lmis */

void read_liquid_metal_ion_emission(void)

{
  int    i, i1, it, it0, it1, ifound, ifound0, ifound1,
         nread, nindex;
  char   line[133];
  int    line_number = 0, lm, nvalues;
  double value[5], c;

  /* find a line starting with "liquid metal ion emission" */

  ifound = find_line
           (dat_file, "liquid metal ion emission", line, &line_number, &it);

  if (ifound)
  {
    param.lmis = 'y';
    lm = line_number;


    if (param.ion == 'y') error_message
    ("Liquid Metal Ion Emission conflict with Gas Ion Emission");

    /* find a line starting with "mass" */

    ifound0 = find_line(dat_file, "mass", line, &line_number, &it0);

    nindex = 0;
    nvalues = 0;

    if (ifound0)
    {

      for (i = 1; i <= 2; ++i)
      {
         nread = sscanf (line+it0+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }

      if (nvalues != 1)  error_message
                         ("MASS should be specified by one value");
      if (value[1] < 1.0) error_message
                          ("MASS should be greater than 1");
      param.mion  = value[1];
    }

    /* find a line starting with "charge" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    ifound1 = find_line(dat_file, "charge", line, &line_number, &it1);

    nindex = 0;
    nvalues = 0;

    if (ifound1)
    {

      for (i = 1; i <= 2; ++i)
      {
         nread = sscanf (line+it1+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }

      if (nvalues != 1)  error_message
                         ("CHARGE should be specified by one value");
      if (value[1] < 1.0) error_message
                          ("CHARGE should be greater than 1");
      param.eion  = value[1];
    }

    constant.e *= param.eion;
    constant.m *= 1836.0 * param.mion;
    c           = 2.99792458e8;
    param.eta   = constant.e / constant.m;
    param.eps0  = param.eta / (2.0*c*c);

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_magnetic_lens for reading if the magnetic lens exists */
/* and if it does set displacement and excitation of mag lens */

void read_magnetic_lens(void)

{
  int    i, i1, it, it1, it2, it3, ifound, ifound1, ifound2, ifound3,
         nindex1, nindex2, nread, length, istart, iend;
  char   line[133];
  int    line_number = 0, ln0, nvalues;
  double value[50];

  /* find a line starting with "magnetic lens " */

  ifound = find_line(dat_file, "magnetic lens", line, &line_number, &it);

  if (ifound)
  {
    param.m = 1;

    length = strlen(line);
    for (i = 1; i <= length; ++i)
    if (isalpha(line[i]))
    {
      i1 = i + 14;
      break;
    }

    if (length > i1 + 1)
    {
      for (i = length; i > i1; --i)
      {
        iend = i;
        if (isalpha(line[i]) || isdigit(line[i])) break;
      }

      for (i = iend; i > i1; --i)
      {
        istart = i;
        if (isspace(line[i]))
        {
          ++istart;
          break;
        }
      }
      strcpy (title.rootm, line+istart);
      title.rootm[iend-istart+1] = '\0';
    }
    else title.rootm[0] = '\0';

    /* initialise zml and at */

    mag.zml = 0.0;
    mag.at  = 0.0;

    ln0 = line_number;

    /* find a line starting with "position" */

    ifound1 = find_line(dat_file, "position", line, &line_number, &it1);

    nindex1 = 0;
    nvalues = 0;
    if (ifound1)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it1+nindex1, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex1 += i1;
        ++nvalues;
      }

      if (nvalues != 1)
      error_message("POSITION should be specified by one value");

      mag.zml = (param.units == 'u')
              ? 1.e-6*(double)value[1] : 1.e-3*(double)value[1];
    }

    /* find a line starting with "excitation" */

    rewind (dat_file);
    for (i = 1; i <= ln0; ++i)
      read_line (dat_file, value);
    line_number = ln0;

    ifound2 = find_line(dat_file, "excitation", line, &line_number, &it2);

    nindex2 = 0;
    nvalues = 0;
    if (ifound2)
    {
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it2+nindex2, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex2 += i1;
        ++nvalues;
      }

      if (nvalues != 1)
        error_message("EXCITATION should be specified by one value");

      mag.at  = (double)value[1];
    }

    /* find a line starting with "axial flux densities" */
    /* the default value was iaxb = 0                   */

    rewind (dat_file);
    for (i = 1; i <= ln0; ++i)
    read_line (dat_file, value);
    line_number = ln0;

    ifound3 = find_line(dat_file, "axial flux densities", line, &line_number, &it3);

    if (ifound3) mag.iaxb = 1;

  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_relativity for reading if the relativistic effect is on or off */

void read_relativity(void)

{
  int  i, i1, it, ifound, length;
  char line[133], term[5];
  int  line_number = 0;

  /* find a line starting with "relativity" */

  ifound = find_line(dat_file, "relativity", line, &line_number, &it);

  if (ifound)
  {
    length = strlen(line);

    /* fing first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    if (length-i1 < 3 || length-i1 > 4)
    error_message ("RELATIVITY can only be specifies as ON or OFF");
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    term[3]  = '\0';
    if (strcmp(term, "off") == 0) param.eps0 = 0.0;
  }

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_exit_plane for reading the position of exit plane */

void read_exit_plane(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "exit plane" */

  ifound = find_line(dat_file, "exit plane", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if (nvalues < 1)
    error_message("EXIT PLANE should be specified by one parameter");

    ray.zexread = (param.units == 'm')
                ? 1.e-3*(double)value[1] : 1.e-6*(double)value[1];
  }
  else  ray.zexread = 1.e8;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_entrance_plane for reading the position of entrance plane */

void read_entrance_plane(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "entrance plane" */

  ifound = find_line(dat_file, "entrance plane", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }

    if (nvalues < 1)
    error_message("EXIT PLANE should be specified by one parameter");

    ray.zenread = (param.units == 'm')
                ? 1.e-3*(double)value[1] : 1.e-6*(double)value[1];
  }
  else  ray.zenread = -1.e8;

  rewind (dat_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_time_step_factor for reading time step control factor dt */

void read_time_step_factor(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[5];

  /* find a line starting with "time step factor" */

  ifound = find_line(ics_file, "time step factor", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 1)
    error_message("TIME STEP FACTOR should be specified by one parameter");

    param.dt = (double)value[1];
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


void read_output_energy_plane(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[5];

  ray.ienergy = 0;

  /* find a line starting with "output energy plane" */

  ifound = find_line(ics_file, "output energy plane", line, &line_number, &it);

  if (ifound)
  {
    for (i = 1; i <= 2; ++i)
    {
      nread = sscanf (line+it+nindex, "%lg%n", &value[i], &i1);
      if (nread < 1) break;
      nindex += i1;
      ++nvalues;
    }
    if (nvalues < 1)
    error_message("OUTPUT ENERGY PLANE should be specified by one parameter");

    ray.zenergy = (param.units == 'm')
                ? 1.e-3*(double)value[1] : 1.e-6*(double)value[1];
    ray.ienergy = 1;
  }

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_source_mesh_data for reading the source mesh data from dat_file */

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


void read_source_mesh_data(void)

{
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, ipjp, iaxis, i1, i2, ii;
  int    line_number = 0, *m, *n, *m2, *n2, ncur;
  double rc, zc0, zc, signrc, zcat;
  int    ifound, it;
  char   line[133];

  m  = new_int_vector (0, arrd.jmax+1);
  n  = new_int_vector (0, arrd.imax+1);
  m2 = new_int_vector (0, arrd.jmax+1);
  n2 = new_int_vector (0, arrd.imax+1);

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &line_number, &it);

  if (!ifound)  error_message("cannot find MESH as the beginning of FE mesh tables");

  /* read mesh.z[] = z-coordinates at principal mesh points */

  read_one_table_data (mesh.z,  m,  n,  &ncolumn,  &nrow, dat_file,
                       arrd.imax, arrd.jmax);

  /* read mesh.r[] = r-coordinates at principal mesh points */

  read_one_table_data (mesh.r, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data (mesh.rcz, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data (mesh.rcr, m2, n2, &ncolumn2, &nrow2, dat_file,
                       arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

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
        mesh.z[iaxis-1] = zc0 + sqrt(rc*rc - mesh.r[iaxis-1]*mesh.r[iaxis-1])
                        * signrc;
      }
    }
  }

  /* set number of finite elements in z and r directions */

  ele.il = n[nrow]    - 1;
  ele.jl = m[ncolumn] - 1;

  if (ele.il > arrd.imax)
     error_message ("Too many mesh lines in r direction");
  if (ele.jl > arrd.jmax)
     error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  ele.ip = 2*ele.il + 1;
  ele.jp = 2*ele.jl + 1;

  /* set ncur for the row number inside emission area */

  if ( param.lmis == 'n')
  {
    ncur = nrow;
    zcat = -1.e6;
    for (k = 1; k <= param.num; ++k)
    for (i = 1; i <= nrow; ++i)
    if (n[i] >= param.it[k][1] && n[i] <= param.it[k][2])
    {
      if (mesh.rcz[i] > 0.0 && zcat < mesh.z[i])
      {
        zcat = mesh.z[i];
        ncur = i+1;
      }
    }
  }
  else ncur = nrow;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
      set_source_z_and_r_coordinates ( m, n, i, j, ncur);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (ele.z, ele.ip, ele.jp, arrd.imm);
  compact_coordinate_values (ele.r, ele.ip, ele.jp, arrd.imm);

  /* shift r-coordinates so that they are all positive */

  shift_r_coordinates();

  /* set r coordinates at the axis exactly to zero */

  ipjp = ele.ip * ele.jp;
  for (i = ele.ip; i <= ipjp; i += ele.ip)  ele.r[i] = 0.0;

  /* set ele.rcc = radii of curvature at each mesh point on cathode surface */

  for (i = 1; i < nrow; ++i)
  {
    i1 = 2*n[i] - 1;
    i2 = 2*n[i+1] - 1;
    for (ii = i1; ii < i2; ++ii)  ele.rcc[ii] = mesh.rcz[i];
  }
  ele.rcc[ele.ip] = mesh.rcz[nrow-1];

  /* set zent = entrance plane */

  ray.zent = (ray.zenread < -1.e7) ? ele.z[ele.ip] : ray.zenread;

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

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
     int *ncolumn, int *nrow, FILE *unit, int imax, int jmax)

{
  int    nvalues, j;
  double *value;

  value = new_double_vector (0, jmax+1);

  /* read mesh line numbers in z direction */
  /* (nvalues = number of columns of data) */

  nvalues = read_line (unit, value);

  /* check nvalues has a suitable value */

  if (nvalues < 2)
     error_message ("Too few principal mesh lines in z direction");

  if (nvalues > jmax)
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

    if (++*nrow > imax)
      error_message ("Too many rows of coordinates in data table");

    n[*nrow] = (int)value[1];

    /* coords converted to metres */

    for (j = 1; j <= *ncolumn; ++j)
    if (param.units == 'u')
      aux[(j-1)*imax + *nrow] = 1.e-6 * value[j+1];
    else
      aux[(j-1)*imax + *nrow] = 1.e-3 * value[j+1];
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


/* set_source_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                    */
/* m[]     = principal mesh line numbers in z direction           */
/* n[]     = principal mesh line numbers in r direction           */


void set_source_z_and_r_coordinates(int m[], int n[], int i, int j, int nrow)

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
  fjba  = 1.0/(double)(jb-ja);
  ax    = 0.0;
  if (rc1 > 0.0 && rc2 > 0.0)
  {
    z10 = set_curvature_centre (iaxis-1, rc1);
    z20 = set_curvature_centre (arrd.imax+iaxis-1, rc2);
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

  set_mesh_point_coordinates (ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, arrd.imm);

}


/**********************************************************************/
/**********************************************************************/


double set_curvature_centre (int i, double rc)

{
  double z1, r1, z2, r2, z0, z21, r21, h, b, al, zx;

  z2  = mesh.z[i];
  r2  = mesh.r[i];
  z1  = mesh.z[i+1];
  r1  = mesh.r[i+1];
  z0  = 0.5*(z1+z2);
  z21 = z2 - z1;
  r21 = r2 - r1;
  h   = 0.5*sqrt(z21*z21+r21*r21);
  b   = (fabs(rc) >= h) ? sqrt(rc*rc-h*h) : 0.0;
  al  = fabs(atan2(z21, r21));
  zx  = z0 - b*cos(al);

  return zx;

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
     double ax, int ja, int jb, int ia, int ib, int imm)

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
       rx = (j-ja == 2*((j-ja)/2)) ? rc1*pow(ax, (double)(j-ja))
          : 0.5*rc1*(pow(ax, (double)(j-ja-1))+pow(ax, (double)(j-ja+1)));
       u  = (rx-rc1) / rc21;
     }
     straight_line_or_circle_arc (&p1x, &p1y, za, ra, zc, rc, rcb, u, -1.0);
     straight_line_or_circle_arc (&p3x, &p3y, zb, rb, zd, rd, rct, u, -1.0);

     for ( i = ia; i <= ib; ++i)
     {
       v  = 1.0 - (double)(i-ia)/fiba;
       straight_line_or_circle_arc (&p2x, &p2y, za, ra, zb, rb, rcl, v, 1.0);
       straight_line_or_circle_arc (&p4x, &p4y, zc, rc, zd, rd, rcr, v, 1.0);
       z[(j-1)*imm+i] = (1.0-v)*p1x + (1.0-u)*p2x + v*p3x + u*p4x
                      - (1.0-u)*(1.0-v)*p1x0 - u*(1-v)*p1x1
                      - (1.0-u)*v*p3x0 - u*v*p3x1;
       r[(j-1)*imm+i] = (1.0-v)*p1y + (1.0-u)*p2y + v*p3y + u*p4y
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
  double xm, ym, dx, dy, ds, s0, xc, yc, theta1, theta2, theta, pi, signrc;

  /* for the straight line (rc == 0) */

  if (rc == 0.0)
  {
    *px = x1 + (x2-x1)*t;
    *py = y1 + (y2-y1)*t;
  }

  /* for the cirvle arc (rc != 0) */
  else
  {
    pi     = 4.0*atan(1.0);
    signrc = (rc > 0.0) ? 1.0 : -1.0;
    xm     = 0.5*(x1+x2);
    ym     = 0.5*(y1+y2);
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

    if (fabs(theta2-theta1) > 1.01*pi)
    {
      if (theta1 < 0.0) theta1 += 2.*pi;
      if (theta2 < 0.0) theta2 += 2.*pi;
    }
    else if (fabs(theta2-theta1) >= 0.99*pi)
    {
      if (slt > 0.0)
      {
        if (rc > 0.0 && theta1 > 0.0) theta1 -= 2.0*pi;
        if (rc < 0.0 && theta1 < 0.0) theta1 += 2.0*pi;
      }
      if (slt < 0.0)
      {
        if (rc > 0.0 && theta1 < 0.0) theta1 += 2.0*pi;
        if (rc < 0.0 && theta1 > 0.0) theta1 -= 2.0*pi;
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
  else if (y == 0.0)  t = (x > 0.0) ? 0.0 : constant.pi;
       else  t = atan2(y, x);

  return t;

}


/**********************************************************************/
/**********************************************************************/


/* compact_coordinate_values for compacting coordinate values in array z[] */


void compact_coordinate_values(double z[], int ip, int jp, int imm)

{
  int i, j, k, l;

  /*  compact values from z[imm*jmm] into z[ip*jp]  */

  k = 0;
  for (j = 1; j <= jp; ++j)
  {
    l = (j-1)*imm;
    for (i = 1; i <= ip; ++i)  z[++k] = z[++l];
  }

}


/**********************************************************************/
/**********************************************************************/


/* function to shift ele.r[] coordinates so they are all positive */
/* the required shift is stored in ele.rshift                     */


void shift_r_coordinates(void)

{
  int    i, n;
  double rmin;

  /* find minimum value of ele.r[] */

  n = ele.ip * ele.jp;

  rmin = ele.r[1];

  for (i = 1; i <= n; ++i)
    if (ele.r[i] < rmin)  rmin = ele.r[i];

  /* set ele.rshift = shift required to make all values of ele.r[] */
  /*                  positive                                     */

  ele.rshift = (rmin < 0.0) ?  -rmin:  0.0;

  /* apply ele.rshift to all values of ele.r[] */

  for (i = 1; i <= n; ++i)  ele.r[i] += ele.rshift;

}


/**********************************************************************/
/**********************************************************************/


void read_electrode_data(void)

{
  int    i, j, ia, ib, ja, jb, iljl, nvalues;
  double value[50];

  /* initialise ele.iflag to zero */

  iljl = ele.il*ele.jl;
  for (i = 1; i <= iljl; ++i) ele.iflag[i] = 0;

  /* initialise ele.jelax (position of the electrode on axis) to zero */

  ele.jelax = 0;

  /* set iflag = 1 for elements adjacent to left-hand boundary */

  for (i = 1; i <= ele.il; ++i) ele.iflag[i] = 1;

  /* set iflag = 2 for elements adjacent to right-hand boundary */

  for (i = iljl-ele.il+1; i <= iljl; ++i) ele.iflag[i] = 2;

  /* set iflag = 3 for elements adjacent to outer boundary */

  i = 1;
  for (j = 1; j <= ele.jl; ++j)
  {
    ele.iflag[i] += 3;
    i += ele.il;
  }

  /* read each line specifying the electrode data */

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in electrode data");
    ja = (int)value[1];
    jb = (int)value[2];
    ia = (int)value[3];
    ib = (int)value[4];

    /* set jelax, if the electrode is on axis */

    if (ib == ele.il+1 && ja > ele.jelax)  ele.jelax = ja;

    /* set iflag for the elements inside and adjacent to the electrode */

    set_flags_inside_or_adjacent_to_material
      (ja, jb, ia, ib, ele.il, ele.jl, ele.iflag);
  }

  /* read each line specifying the dielectrics data */

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in electrode data");
    ja = (int)value[1];
    jb = (int)value[2];
    ia = (int)value[3];
    ib = (int)value[4];

    /* set iflag for the elements inside and adjacent to the dielectrics */

    set_flags_inside_or_adjacent_to_material
      (ja, jb, ia, ib, ele.il, ele.jl, ele.iflag);
  }

}


/**********************************************************************/
/**********************************************************************/


void set_flags_inside_or_adjacent_to_material(int ja, int jb,
     int ia, int ib, int il, int jl, int iflag[])

{
  int k, k1, k2, ka, kb, kc, kd;

  /* if ja == jb == 1 (i.e. cathode), return */

  if (ja == 1 && jb == 1)  return;

  /* set iflag to 10 inside the material */

  kc = (ja-1)*il + ib - 1;  /* index number for lower  left corner */
  kd = (jb-2)*il + ib - 1;  /* index number for lower right corner */
  ka = kc - (ib-ia) + 1;    /* index number for upper  left corner */
  kb = kd - (ib-ia) + 1;    /* index number for upper right corner */

  if (kc < kd)
  for (k2 = kc; k2 <= kd; k2 += il)
  {
    k1 = k2 - (ib-ia) + 1;
    if (k1 < k2)
    for (k = k1; k <= k2; ++k) iflag[k] = 10;
  }

  /* for elements on the left of the material, set iflag to 2 */

  if (ja > 2)  for (k = ka - il; k <= kc - il; ++k)
                 if (iflag[k] < 10)  iflag[k] += 2;

  /* for elements on the right of the material, set iflag to 1 */

  if (jb < jl)  for (k = kb + il; k <= kd + il; ++k)
                  if (iflag[k] < 10)  iflag[k] += 1;

  /* for elements above the material, set iflag to 6 */

  if (ia > 2)  for (k = ka-1; k <= kb-1; k += il)
                 if (iflag[k] < 10)  iflag[k] += 6;

  /* for elements below the material, set iflag to 3 */

  if (ib < il)  for (k = kc+1; k <= kd+1; k += il)
                  if (iflag[k] < 10)  iflag[k] += 3;

}


/**********************************************************************/
/**********************************************************************/


void read_source_potentials(void)

{
  int    i, j, k, j5, ja, jb, jc;
  double value[50];

  /* skip over four lines on pot_file */

  read_line (pot_file, value);
  read_line (pot_file, value);
  read_line (pot_file, value);
  read_line (pot_file, value);

  /* set j5 = first integer equal to or greater than jp  */
  /*          which is an exact multiple of 5            */

  j5 = ((ele.jp+4)/5) *5;

  /* loop for reading values of v in groups of 5 */

  for (jc = 5; jc <= j5; jc += 5)
  {

    /* set range of values of j which are to be read */

    ja = jc - 4;
    jb = jc;
    if (jb > ele.jp) jb = ele.jp;

    read_line (pot_file, value);

    /* read electrostatic potential values v for each value of i */

    for (i = 1; i <= ele.ip; ++i)
    {
      read_line (pot_file, value);
      k = 1;
      for (j = ja; j <= jb; ++j) ele.v[(j-1)*ele.ip+i] = value[++k];
    }
    read_line (pot_file, value);
  }
  read_line (pot_file, value);

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_lens_data(void)

{
  if (param.m == 1)
  {
    open_mag_lens_files();

    set_mag_lens_array_dimensions();

    allocate_mag_lens_memory();

    read_magnetic_lens_title();

    if (mag.iaxb)  read_axial_magnetic_fields();
    else
    {
      read_magnetic_lens_mesh_data();

      read_polepiece_data();

      read_magnetic_potentials();
    }
  }
  else mag.imag = 0;

}


/**********************************************************************/
/**********************************************************************/


void open_mag_lens_files(void)
{
  if (title.rootm[0] == '\0')
  {
    printf ("\nEnter Magnetic Lens Root Filename:     ");
    gets(title.rootm);
  }

  printf("\nOpening files:\n\n");

  if (mag.iaxb)
    mlaxb_file = open_one_file (title.rootm, "axb", "r");
  else
  {
    mldat_file = open_one_file (title.rootm, "dat", "r");
    mlpot_file = open_one_file (title.rootm, "pot", "r");
  }

}


/*********************************************************************/
/*********************************************************************/


/* set_mag_lens_array_dimensions for setting the array dimensions */
/* from input data file mldat_file                                */

void set_mag_lens_array_dimensions(void)

{
  int    nvalues, i;
  char   line[133], term[11];
  double value[250];

  /*  read arrd.jmaxb for axial magnetic flux density distribution */

  if (mag.iaxb)
  {
    /* skip over 7 lines */

    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);

    arrd.jmaxb = 0;
    do
    {
      nvalues = read_line (mlaxb_file, value);
      if (nvalues == 2)  ++arrd.jmaxb;
      else               break;
    }
    while (1);
    rewind (mlaxb_file);

  }

  /*  read arrd.jm for axial magnetic flux density distribution */

  else
  {

    /*  read magnetic scalar or vector potential from mlpot_file and set ksv  */

    read_line (mlpot_file, value);
    read_line (mlpot_file, value);
    fgets (line, 132, mlpot_file);
    for (i = 0; i <= 9; ++i)
    term[i] = (char)tolower((int)line[i+9]);
    term[10] = '\0';

    mag.ksv = 0;
    if (strcmp(term, "potentials") == 0)  mag.ksv = 1;
    if (strcmp(term, "magnetic f") == 0)  mag.ksv = 2;

    if (mag.ksv == 0)
    error_message("Wrong version of magnetic lens program has been used");

    rewind (mlpot_file);

    /* skip over three lines on mldat_file */

    read_line (mldat_file, value);  /* skip one line */
    nvalues = read_line (mldat_file, value);  /* set mag.nsym */
    mag.nsym = (nvalues >= 2) ? (int)value[2] : 0;
    read_line (mldat_file, value);  /* skip one line */

    /*  read maximum mesh line number jmaxl in z direction  */

    nvalues     = read_line (mldat_file, value);
    arrd.jmaxl0 = (int)value[nvalues];
    arrd.jmaxl  = (mag.nsym == 0) ? arrd.jmaxl0 : 2*arrd.jmaxl0 - 1;

    /*  read maximum mesh line number imaxl in r direction  */

    while (1)
    {
      nvalues = read_line (mldat_file, value);
      if (nvalues == 0) break;
      arrd.imaxl = (int)value[1];
    }

    rewind (mldat_file);

    /*  set some relevant array dimensions  */

    arrd.imml  = 2*arrd.imaxl - 1; /* maximum mesh point number in r direction */
    arrd.jmml  = 2*arrd.jmaxl - 1; /* maximun mesh point number in z direction */
    arrd.ijml  = arrd.imaxl*arrd.jmaxl; /* maximum total mesh line number */
    arrd.ijmml = arrd.imml*arrd.jmml;   /* maximum total mesh point number */
  }

}


/*********************************************************************/
/*********************************************************************/


/* allocate_mag_lens_memory for allocating memory dynamically for ml arrays */

void allocate_mag_lens_memory(void)

{

  if (mag.iaxb)
  {
    /* arrays related to the axial magnetic fields */

    mag.z0  = new_double_vector (0, arrd.jmaxb+1);
    mag.b0  = new_double_vector (0, arrd.jmaxb+1);

    mag.zax = new_double_vector (0, arrd.jmm+1);
    mag.b   = new_double_vector (0, arrd.jmm+1);
    mag.b1  = new_double_vector (0, arrd.jmm+1);
    mag.b2  = new_double_vector (0, arrd.jmm+1);
    mag.b3  = new_double_vector (0, arrd.jmm+1);
  }

  else
  {

    /* arrays related to the mesh of magnetic lens */

    meshl.z   = new_double_vector (0, arrd.ijml+1);
    meshl.r   = new_double_vector (0, arrd.ijml+1);
    meshl.rcz = new_double_vector (0, arrd.ijml+1);
    meshl.rcr = new_double_vector (0, arrd.ijml+1);

    mag.z     = new_double_vector (0, arrd.ijmml+1);
    mag.r     = new_double_vector (0, arrd.ijmml+1);
    mag.v     = new_double_vector (0, arrd.ijmml+1);

    mag.amap  = new_double_vector (0, arrd.ijml*NPTS+1);
    mag.bmap  = new_double_vector (0, arrd.ijml*NPTS+1);
    mag.duv   = new_double_vector (0, arrd.ijml*NPDS+1);

    mag.iflag = new_int_vector (0, arrd.ijml+1);
    mag.fflag = new_char_vector (0, arrd.ijml+1);

    mag.iqi   = new_int_vector (0, arrd.lmax+1);
    mag.jqi   = new_int_vector (0, arrd.lmax+1);
  }

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_lens_title(void)

{
  double value[50];

  if (mag.iaxb)
  {
    fgets (title.titlem, 132, mlaxb_file);

    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
    read_line (mlaxb_file, value);
  }
  else
  {
    fgets (title.titlem, 132, mldat_file);

    read_line (mldat_file, value);
    read_line (mldat_file, value);
  }

}


/**********************************************************************/
/**********************************************************************/


void read_axial_magnetic_fields(void)

{
  int    i, j, ipjp;
  double value[50];
  double zmin, zmax, dz;
  double *b01, *b02, *b03;

  mag.jmaxb = arrd.jmaxb;

  /* allocate b01, b02 and b03 */

  b01 = new_double_vector (0, mag.jmaxb+1);
  b02 = new_double_vector (0, mag.jmaxb+1);
  b03 = new_double_vector (0, mag.jmaxb+1);

  /* set zmin and zmax for the minimum and maximum of gun region */

  zmin = zmax = ele.z[1];
  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  {
    if (zmin > ele.z[i]) zmin = ele.z[i];
    if (zmax < ele.z[i]) zmax = ele.z[i];
  }

  /* set mag.zax as the axial positions of mesh points */

  dz = (zmax-zmin)/(double)ele.jp;
  mag.zax[1] = zmin;
  for (j = 2; j < ele.jp; ++j)  mag.zax[j] = mag.zax[j-1] + dz;
  mag.zax[ele.jp] = zmax;

  /* read mag.b0 form mlaxb_file */

  for (i = 1; i <= mag.jmaxb; ++i)
  {
    read_line (mlaxb_file, value);
    mag.z0[i] = (param.units == 'u')
              ? 1.e-6*(double)value[1]+mag.zml : 1.e-3*(double)value[1]+mag.zml;
    mag.b0[i] = (double)value[2];
  }
  rewind (mlaxb_file);

  /* interpolate and differentiate flux density distribution */
  /* using cubic spline technique                            */

  calculate_derivatives(mag.z0, mag.b0, mag.jmaxb, b01);
  calculate_derivatives(mag.z0, b01, mag.jmaxb, b02);
  calculate_derivatives(mag.z0, b02, mag.jmaxb, b03);

  interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, mag.zax, mag.b, arrd.jmm);
  interpolate_flux_densities(mag.z0, b01, mag.jmaxb, mag.zax, mag.b1, arrd.jmm);
  interpolate_flux_densities(mag.z0, b02, mag.jmaxb, mag.zax, mag.b2, arrd.jmm);
  interpolate_flux_densities(mag.z0, b03, mag.jmaxb, mag.zax, mag.b3, arrd.jmm);

  delete_double_vector (b01, 0);
  delete_double_vector (b02, 0);
  delete_double_vector (b03, 0);

}


/**********************************************************************/
/**********************************************************************/


/* calculate_derivatives for calculating the derivatives using */
/* cubic spline technique                                      */

void calculate_derivatives(double z[], double b[], int n, double b1[])

{
  int    i;
  double *s, *a, *d;

  s = new_double_vector (0, n+1);
  a = new_double_vector (0, n+1);
  d = new_double_vector (0, n+1);

  /* caluclate the cubic spline coefficients s and d */

  calculate_cubic_spline_coefficients (z, b, n, s, a, d);

  /* calculate the first derivative b1 */

  for (i = 1; i < n; ++i)
  b1[i] = (b[i+1]-b[i])/d[i] - (s[i]+s[i]+s[i+1])*d[i]/6.0;
  b1[n] = (b[n]-b[n-1])/d[n-1] + s[n-1]*d[n-1]/6.0;

  delete_double_vector (s, 0);
  delete_double_vector (a, 0);
  delete_double_vector (d, 0);

}


/**********************************************************************/
/**********************************************************************/


/* calculate_cubic_spline_coefficients for calculating cubic spline */
/* coefficients s                                                   */

void calculate_cubic_spline_coefficients (double x[], double y[], int n,
     double s[], double a[], double d[])

{
  int    i, j;
  double p;

  /* set coefficients d = intervals in x */

  for (i = 1; i < n; ++i) d[i] = x[i+1] - x[i];

  /* set coefficients a and b of symmetric matrix equation */
  /* coefficients b are stored in s                        */

  for (i = 2; i < n; ++i)
  {
    s[i] = 6.0*((y[i+1]-y[i])/d[i] - (y[i]-y[i-1])/d[i-1]);
    a[i] = 2.0*(d[i-1]+d[i]);
  }

  /* solve symmetric matrix equation a * s = b (solution s overwrites b) */

  /* step 1 - gaussian elimination */

  for (i = 3; i < n; ++i)
  {
    p     = d[i-1] / a[i-1];
    s[i] -= p*s[i-1];
    a[i] -= p*d[i-1];
  }

  /* step 2 - backward substitution */

  s[n-1] = s[n-1] / a[n-1];
  for (j = 2; j < n-1; ++j)
  {
    i = n - j;
    s[i] = (s[i]-d[i]*s[i+1])/a[i];
  }

  /* insert zero end curvature conditions s[1] = s[n] = 0 */

  s[1] = 0.0;
  s[n] = 0.0;

}


/**********************************************************************/
/**********************************************************************/


/* interpolate_flux_densities for interpolating flux density distribution */
/* at some z coordinates for source using a cubic spline curve            */

void interpolate_flux_densities (double z0[], double b0[], int n0,
     double z[], double b[], int n)

{
  int    i, j, k, jp;
  double *s, *t, *u;
  double h, as, bs, cs, ds, d1, d2;

  s = new_double_vector (0, n0+1);
  t = new_double_vector (0, n0+1);
  u = new_double_vector (0, n0+1);

  /* caluclate the cubic spline coefficients s and u */

  calculate_cubic_spline_coefficients (z0, b0, n0, s, t, u);

  /* initialise i and j */
  /* i is used in accessing elements of z and b   */
  /* j is used in accessing elements of z0, b0, s */

  i = 1;
  j = 0;

  /* calculate interpolation coefficients */

  label1:
  ++j;

  jp = j + 1;
  if (jp > n0) goto label4;

  h  = z0[jp] - z0[j];
  as = s[j]/(6.0*h);
  bs = s[jp]/(6.0*h);
  cs = b0[j]/h - s[j]*h/6.0;
  ds = b0[jp]/h - s[jp]*h/6.0;

  /* if z[i] <= z0[1],  set b[i] = b0[1]  */
  /* if z[i] >= z0[n0], set b[i] = b0[n0] */

  label2:
  if (z[i] <= z0[1])
  {
    b[i] = b0[1];
    goto label3;
  }

  if (z[i] >= z0[n0])
  {
    b[i] = b0[n0];
    goto label3;
  }

  /* if z[i] is greater than z0[j+1], increase j by 1 and recalculate */
  /* interpolation coefficients                                       */

  if (z[i] > z0[jp])  goto label1;
  else
  {
    d1 = z0[jp] - z[i];
    d2 = z[i]   - z0[j];
    b[i] = as*d1*d1*d1 + bs*d2*d2*d2 + cs*d1 + ds*d2;
  }

  /* increment i by 1 */

  label3:
  ++i;
  if (i <= n && jp <= n0)  goto label2;

  label4:
  if (jp > n0 && i < n)
    for (k = 1; k <= n; ++k)  b[k] = b0[n0];

  delete_double_vector (s, 0);
  delete_double_vector (t, 0);
  delete_double_vector (u, 0);

}


/**********************************************************************/
/**********************************************************************/


/* read_magnetic_lens_mesh_data for reading the magnetic lens mesh data */
/* from mldat_file                                                      */

/*  ncolumn = number of columns in mesh data table          */
/*  nrow    = number of rows    in mesh data talbe          */
/*  z[]     = z coordinates at each mesh point              */
/*  r[]     = r coordinates at each mesh point              */
/*  il      = number of mesh lines in r direction           */
/*  jl      = number of mesh lines in z direction           */
/*  ip      = number of mesh points in r direction          */
/*  jp      = number of mesh points in z direction          */
/*  m[]     = principal mesh line numbers in z direction    */
/*  n[]     = principal mesh line numbers in r direction    */

void read_magnetic_lens_mesh_data(void)
{
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, l, ipjp, ipjp0;
  int    *m, *n, *m2, *n2;
  double zsym2;

  m   = new_int_vector (0, arrd.jmaxl0+1);
  n   = new_int_vector (0, arrd.imaxl+1);
  m2  = new_int_vector (0, arrd.jmaxl0+1);
  n2  = new_int_vector (0, arrd.imaxl+1);

  /* read meshl.z[] = z-coordinates at principal mesh points */

  read_one_table_data (meshl.z,  m,  n,  &ncolumn,  &nrow, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  /* read meshl.r[] = r-coordinates at principal mesh points */

  read_one_table_data (meshl.r, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read meshl.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data (meshl.rcz, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data (meshl.rcr, m2, n2, &ncolumn2, &nrow2, mldat_file,
                       arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* set number of finite elements in z and r directions */

  mag.il  = n[nrow]    - 1;
  mag.jl0 = m[ncolumn] - 1;

  mag.jl  = (mag.nsym == 0) ? mag.jl0 : 2*mag.jl0;

  if (mag.il > arrd.imaxl) error_message ("Too many mesh lines in r direction");
  if (mag.jl > arrd.jmaxl) error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  mag.ip  = 2*mag.il + 1;
  mag.jp0 = 2*mag.jl0 + 1;
  mag.jp  = 2*mag.jl + 1;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
    set_mag_lens_z_and_r_coordinates ( m, n, i, j);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (mag.z, mag.ip, mag.jp0, arrd.imml);
  compact_coordinate_values (mag.r, mag.ip, mag.jp0, arrd.imml);

  /* if mag.nsym = 1, set the positive half of z and r coordinates */

  if (mag.nsym == 1)
  {
    ipjp0 = mag.ip * mag.jp0;

    zsym2 = 2*mag.z[ipjp0];
    for (j = mag.jp0+1; j <= mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      l = (2*mag.jp0-j-1)*mag.ip + i;
      mag.z[k] = zsym2 - mag.z[l];
      mag.r[k] = mag.r[l];
    }
  }

  /* set r coordinates at the axis exactly to zero */

  ipjp  = mag.ip * mag.jp;
  for (i = mag.ip; i <= ipjp; i += mag.ip)  mag.r[i] = 0.0;

  /* add the shift of magnetic lens mag.zml into z coordinates */

  for ( i = 1; i <= ipjp; ++i) mag.z[i] += mag.zml;

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

}


/**********************************************************************/
/**********************************************************************/


/* set_mag_lens_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                      */
/* m[]     = principal mesh line numbers in z direction             */
/* n[]     = principal mesh line numbers in r direction             */


void set_mag_lens_z_and_r_coordinates(int m[], int n[], int i, int j)

{
  int    ia, ib, ja, jb, iaa, iba, iab, ibb;
  double zaa, zba, zab, zbb, raa, rba, rab, rbb, rcl, rcr, rct, rcb;

  /* set mesh point numbers (ia, ib, ja, jb) on four edges of the block */

  ia   = 2*n[i-1] - 1;  /* mesh point number i on upper edge */
  ib   = 2*n[i]   - 1;  /* mesh point number i on lower edge */
  ja   = 2*m[j-1] - 1;  /* mesh point number j on  left edge */
  jb   = 2*m[j]   - 1;  /* mesh point number j on right edge */

  /* set z and r coordinates at four vertices of the block */

  iaa  = (j-2)*arrd.imaxl + i-1;  /* index number for upper left vertex */
  iba  = (j-2)*arrd.imaxl + i;    /* index number for lower left vertex */
  iab  = (j-1)*arrd.imaxl + i-1;  /* index number for upper right vertex */
  ibb  = (j-1)*arrd.imaxl + i;    /* index number for lower right vertex */

  zaa = meshl.z[iaa];
  zba = meshl.z[iba];
  zab = meshl.z[iab];
  zbb = meshl.z[ibb];

  raa = meshl.r[iaa];
  rba = meshl.r[iba];
  rab = meshl.r[iab];
  rbb = meshl.r[ibb];

  /* set radii of curvature at four sides of the block */

  rcl = meshl.rcz[iaa];  /* radius of curvature on  left edge */
  rcr = meshl.rcz[iab];  /* radius of curvature on right edge */

  rct = meshl.rcr[iaa];  /* radius of curvature on upper edge */
  rcb = meshl.rcr[iba];  /* radius of curvature on lower edge */

  /*  set z and r coordinates of mesh points in the block  */
  /*  using linear Coons patch                             */

  set_mesh_point_coordinates (mag.z, mag.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, 0.0, 0.0, 0.0, ja, jb, ia, ib, arrd.imml);

}


/**********************************************************************/
/**********************************************************************/


void read_polepiece_data(void)

{
  int    i, j, ia, ib, ja, jb, jax, jbx, iljl, nvalues;
  double value[50];

  /* initialise mag.iflag to zero */

  iljl = mag.il * mag.jl;
  for (i = 1; i <= iljl; ++i) mag.iflag[i] = 0;

  /* set iflag = 1 for elements adjacent to left-hand boundary */

  for (i = 1; i <= mag.il; ++i) mag.iflag[i] = 1;

  /* set iflag = 2 for elements adjacent to right-hand boundary */

  for (i = iljl-mag.il+1; i <= iljl; ++i) mag.iflag[i] = 2;

  /* set iflag = 3 for elements adjacent to outer boundary */

  i = 1;
  for (j = 1; j <= mag.jl; ++j)
  {
    mag.iflag[i] += 3;
    i += mag.il;
  }

  /* read each line specifying the polepiece data */

  while (1)
  {
    nvalues = read_line (mldat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in polepiece data");
    ja   = (int)value[1];
    jb   = (int)value[2];
    ia   = (int)value[3];
    ib   = (int)value[4];

    /* set iflag for the elements inside and adjacent to the polepiece */

    set_flags_inside_or_adjacent_to_material
      (ja, jb, ia, ib, mag.il, mag.jl, mag.iflag);

    /* if mag.nsym = 1, set iflag for the elements on the positive half plane */

    if (mag.nsym == 1)
    {
      jax = 2*(mag.jl0+1) - jb;
      jbx = 2*(mag.jl0+1) - ja;

      set_flags_inside_or_adjacent_to_material
        (jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag);
    }
  }

  /*  for vector potentials, specify coil windings  */

  if (mag.ksv == 2)
  {
    do
    {
      nvalues = read_line (mldat_file, value);
      if (nvalues > 4)
      {
        ja = (int)value[1];
        jb = (int)value[2];
        ia = (int)value[3];
        ib = (int)value[4];
        set_flags_inside_or_adjacent_to_material
          (ja, jb, ia, ib, mag.il, mag.jl, mag.iflag);

        if (mag.nsym == 1)
        {
          jax = 2*(mag.jl0+1) - jb;
          jbx = 2*(mag.jl0+1) - ja;

          set_flags_inside_or_adjacent_to_material
            (jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag);
        }
      }
      else if (nvalues == 0) break;
      else error_message ("Wrong data specifying coil windings");
    } while (1);

  }

  /*  read excitation from mlpot_file  */

  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  nvalues = read_line (mlpot_file, value);
  if (nvalues > 0)  mag.ani = (double)value[1];
  else
  error_message("Wrong version of magnetic lens program has been used");

  rewind (mlpot_file);

}


/**********************************************************************/
/**********************************************************************/


void read_magnetic_potentials(void)

{
  int    i, j, k, l, j5, ja, jb, jc, ipjp, ipjp0;
  double value[50], factor, vc, pi2;

  /* skip over four lines on mlpot_file */

  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);

  /* set j5 = first integer equal to or greater than mag.jp0  */
  /*          which is an exact multiple of 5                 */

  j5 = ((mag.jp0+4)/5) *5;

  /* loop for reading values of mag.v in groups of 5 */

  for (jc = 5; jc <= j5; jc += 5)
  {

    /* set range of values of j which are to be read */

    ja = jc - 4;
    jb = jc;
    if (jb > mag.jp0) jb = mag.jp0;

    read_line (mlpot_file, value);

    /* read magnetic potential values mag.v for each value of i */

    for (i = 1; i <= mag.ip; ++i)
    {
      read_line (mlpot_file, value);
      k = 1;
      for (j = ja; j <= jb; ++j) mag.v[(j-1)*mag.ip+i] = value[++k];
    }
    read_line (mlpot_file, value);
  }
  read_line (mlpot_file, value);

  /* if mag.nsym = 1, set magnetic potentials at positive half plane */

  ipjp  = mag.ip * mag.jp;

  if (mag.nsym == 1)
  {

    if (mag.ksv == 1)
    {
      ipjp0 = mag.ip*mag.jp0;
      vc    = mag.v[ipjp0];

      for (j = mag.jp0+1; j <= mag.jp; ++j)
      for (i = 1; i <= mag.ip; ++i)
      {
        k = (j-1)*mag.ip + i;
        l = (2*mag.jp0-j-1)*mag.ip + i;
        mag.v[k] = 2.0*vc - mag.v[l];
      }
    }
    else
    {
      for (j = mag.jp0+1; j <= mag.jp; ++j)
      for (i = 1; i <= mag.ip; ++i)
      {
        k = (j-1)*mag.ip + i;
        l = (2*mag.jp0-j-1)*mag.ip + i;
        mag.v[k] = mag.v[l];
      }
    }
  }

  /* for vector potential (ksv == 2), set v = r*a  */

  if (mag.ksv == 2)
  {
    pi2 = 8.0*atan(1.0);
    for (i = 1; i <= ipjp; ++i)  mag.v[i] /= pi2;
  }


  /* find factor for potentials */

  factor = mag.at/mag.ani;

  /* multiply the potentials by the exciation factor */

  for (i = 1; i <= ipjp; ++i)  mag.v[i] *= factor;

}


/**********************************************************************/
/**********************************************************************/


void set_source_and_ml_mapping_coefficients(void)

{

  /* set mapping coefficients array for electron source */

  set_mapping_coefficients_array
    (ele.z, ele.r, ele.amap, ele.bmap, ele.il, ele.jl);

  /* if param.m = 1, set mapping coefficients array for mag lens */

  if (param.m == 1) set_mapping_coefficients_array
    (mag.z, mag.r, mag.amap, mag.bmap, mag.il, mag.jl);

}


/**********************************************************************/
/**********************************************************************/


void set_mapping_coefficients_array(double z[], double r[],
     double amap[], double bmap[], int il, int jl)

{
  int    il1, ip, i, j, k = 0, l, i2, j2, kp = 0, kq = 0;
  double z1, z2, z3, z4, z5, z6, z7, z8, z9;
  double r1, r2, r3, r4, r5, r6, r7, r8, r9;

  /* loops for each element                                        */
  /* the number of elements in vertical direction is set to il + 1 */
  /* which is one more than the actual number of elements          */

  il1 = il + 1;
  ip  = il + il +1;
  l   = 0;
  for (j = 1; j <= jl; ++j)
  {
    j2 = j + j - 2;

    for (i = 1; i <= il1; ++i)
    {

    /* set z and r coordinates at 9 points of an element */

      if (i < il1)
      {
        i2 = i + i -1;
        k  = j2*ip + i2;
        kp = k  + ip;
        kq = kp + ip;

        z1 = z[k];
        z2 = z[k+1];
        z3 = z[k+2];
        z4 = z[kp];
        z5 = z[kp+1];
        z6 = z[kp+2];
        z7 = z[kq];
        z8 = z[kq+1];
        z9 = z[kq+2];

        r1 = r[k];
        r2 = r[k+1];
        r3 = r[k+2];
        r4 = r[kp];
        r5 = r[kp+1];
        r6 = r[kp+2];
        r7 = r[kq];
        r8 = r[kq+1];
        r9 = r[kq+2];
      }
      else
      {
        z1 = z3;
        z3 = z[k];
        z4 = z6;
        z6 = z[kp];
        z7 = z9;
        z9 = z[kq];

        r1 = 0.0;
        r2 = -r2;
        r3 = -r[k];
        r4 = 0.0;
        r5 = -r5;
        r6 = -r[kp];
        r7 = 0.0;
        r8 = -r8;
        r9 = -r[kq];
      }

      /*  set mapping coefficients amap and bmap  */

      amap[l+1] = z5;
      amap[l+2] = 0.5  * (-z2+z8);
      amap[l+3] = 0.5  * ( z4-z6);
      amap[l+4] = 0.25 * (-z1+z3+z7-z9);
      amap[l+5] = 0.5  * ( z8-z5-z5+z2);
      amap[l+6] = 0.5  * ( z4-z5-z5+z6);
      amap[l+7] = 0.25 * ( z1-z3-z4-z4+z6+z6+z7-z9);
      amap[l+8] = 0.25 * (-z1+z2+z2-z3+z7-z8-z8+z9);
      amap[l+9] = 0.25 * ( z1-z2-z2+z3-z4-z4+4.0*z5-z6-z6+z7-z8-z8+z9);

      bmap[l+1] = r5;
      bmap[l+2] = 0.5  * (-r2+r8);
      bmap[l+3] = 0.5  * ( r4-r6);
      bmap[l+4] = 0.25 * (-r1+r3+r7-r9);
      bmap[l+5] = 0.5  * ( r8-r5-r5+r2);
      bmap[l+6] = 0.5  * ( r4-r5-r5+r6);
      bmap[l+7] = 0.25 * ( r1-r3-r4-r4+r6+r6+r7-r9);
      bmap[l+8] = 0.25 * (-r1+r2+r2-r3+r7-r8-r8+r9);
      bmap[l+9] = 0.25 * ( r1-r2-r2+r3-r4-r4+4.0*r5-r6-r6+r7-r8-r8+r9);
      l += (int)NPTS;
    }
  }

}


/**********************************************************************/
/**********************************************************************/


void initialise_variables(void)

{
  int    i, iljl;
  double zsmax, zmmax;

  /* initialise elecstatic flags to '0' */

  iljl = ele.il * ele.jl;
  for (i = 1; i <= iljl; ++i) ele.fflag[i] = '0';

  /* initialise magnetic flags to '0' */

  if (param.m == 1 && mag.iaxb == 0)
  {
    iljl = mag.il*mag.jl;
    for (i = 1; i <= iljl; ++i) mag.fflag[i] = '0';
  }

  /* set ray.zexit = position of the exit plane */

  if (ele.jelax > 0 && param.it[1][2] == ele.ip)
    ray.zexit = ele.z[(2*ele.jelax-1)*ele.ip];
  else
  {
    zsmax = ele.z[ele.ip*ele.jp];
    zmmax = (param.m == 1 && mag.iaxb == 0) ? mag.z[mag.ip*mag.jp] : -1.e7;
    ray.zexit =  (zsmax > zmmax) ? zsmax : zmmax;
  }

  if (ray.zexit > ray.zexread)  ray.zexit = ray.zexread;

  ray.t0 = 0.0;

  /*  set record length in the direct access file  */

  ray.recl   = 2 * sizeof(double);
  ray.itstep = 0;

}


/**********************************************************************/
/**********************************************************************/


void read_initial_conditions_for_el(void)

{
  int    nvalues;
  double value[50], zi, xi, yi, xdi, ydi, vi, ve, ei, vdot,
         sina, cosa, sinp, cosp, delta;
  char   line[251];

  delta = 1.e-3*(ele.z[2*ele.ip]-ele.z[ele.ip]);

  /* read z coordinate and energy at the exit plane */

  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  fgets (line, 250, gres_file);
  sscanf(line+33,"%lg",&zi);
  read_line (gres_file, value);
  fgets (line, 250, gres_file);
  sscanf(line+33,"%lg",&vi);
  read_line (gres_file, value);
  fgets (line, 250, gres_file);
  sscanf(line+33,"%lg",&param.dt);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);

  /* skip over table of initial trajectory conditions the previous source/lens*/

  do
  {
    nvalues = read_line (gres_file, value);
    if (nvalues == 0)   break;
  }
  while (1);

  /* read the trajectory conditions at exit plane of previous source/lens */

  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);
  read_line (gres_file, value);

  ray.nti = 0;
  do
  {
    nvalues = read_line (gres_file, value);
    if (nvalues != 0)
    {
      if (fabs(value[2]-zi) <= delta)
      {
        ++ray.nti;
        if (ray.nti > arrd.lmax)
        error_message ("Number of rays exceeds dimension of array");

        ray.dv[ray.nti]  = value[1];
        ve  = vi + ray.dv[ray.nti];
        xi  = value[3];
        yi  = value[4];
        xdi = value[5];
        ydi = value[6];
        ei   = ve*(1.0+param.eps0*ve);

        /*  set zqi, xqi, yqi = coordinates of initial ray  */

        ray.zq = ray.zent;
        if (param.units == 'm')
        {
          ray.xq = 1.e-3*xi;
          ray.yq = 1.e-3*yi;
        }
        else
        {
          ray.xq = 1.e-6*xi;
          ray.yq = 1.e-6*yi;
        }
        ray.alpha  = atan(xdi);
        ray.phi    = atan(ydi);

        compute_initial_ray_coordinates ();

        vdot = sqrt(2.*param.eta*ei);
        sina = sin(ray.alpha);
        cosa = sqrt(1.0-sina*sina);
        sinp = sin(ray.phi);
        cosp = sqrt(1.0-sinp*sinp);
        ray.xqi[ray.nti] = ray.xq;
        ray.yqi[ray.nti] = ray.yq;
        ray.zqi[ray.nti] = ray.zq;
        ray.xdi[ray.nti] = vdot*sina*cosp;
        ray.ydi[ray.nti] = vdot*sina*sinp;
        ray.zdi[ray.nti] = vdot*cosa;

        ray.rct[ray.nti] = sqrt(ray.xq*ray.xq+ray.yq*ray.yq);
        ray.zct[ray.nti] = ray.zq;

        ele.iqi[ray.nti] = ele.iq;
        ele.jqi[ray.nti] = ele.jq;

        if (param.m)
        {
          mag.iqi[ray.nti] = mag.iq;
          mag.jqi[ray.nti] = mag.jq;
        }
      }
    }
    else  break;

  } while(1);

  ele.vcat = ele.v[ele.ip] - vi;

}


/**********************************************************************/
/**********************************************************************/


/*  compute_initial_ray_coordinates for computing ray coordinates  */
/*  inside electrostatic or magnetic lens                          */


void compute_initial_ray_coordinates (void)

{
  double zqe, xqe, yqe, zqm, xqm, yqm;

  ray.rq  = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);

  /*  compute the ray position at left boundary of electrostatic lens  */

  if (ray.zq <= ele.z[ele.ip])
    set_ray_position_in_el (&zqe, &xqe, &yqe, &ele.iq, &ele.jq);
  else
    compute_initial_parameters (ele.z, ele.r, ele.amap, ele.bmap,
                  &zqe, &xqe, &yqe, &ele.iq, &ele.jq, ele.ip, ele.jp);

  /*  set new zq, xq and yq = coordinates at electrostatic lens */

  ray.zq = zqe;
  ray.xq = xqe;
  ray.yq = yqe;

  /*  if there is a magnetic lens (param.m = 1),         */
  /*  compute the relevant parameters for magnetic lens  */

  if (param.m)  compute_initial_parameters (mag.z, mag.r, mag.amap, mag.bmap,
                  &zqm, &xqm, &yqm, &mag.iq, &mag.jq, mag.ip, mag.jp);

}


/**********************************************************************/
/**********************************************************************/


void set_ray_position_in_el (double *z0, double *x0, double *y0,
     int *iq, int *jq)

{
  int    i, l, loa;
  double tal, cph, sph;
  double zi, xi, yi;

  /*  set some variables  */

  tal     = tan(ray.alpha);
  cph     = cos(ray.phi);
  sph     = sin(ray.phi);

  zi  = ray.zq;
  xi  = ray.xq;
  yi  = ray.yq;

  loa    = 0;

  /*  set the intersection point between ray and the left boundary  */

  *jq = 1;
  for (i = 1; i <= ele.il; ++i)
  {
    l   = (i-1)*2 + 1;
    loa = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
          ele.z[l], ele.r[l], ele.z[l+1], ele.r[l+1]);
    if (loa)
    {
      *iq = i;
      break;
    }

    l   = (i-1)*2 + 2;
    loa = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
          ele.z[l], ele.r[l], ele.z[l+1], ele.r[l+1]);
    if (loa)
    {
      *iq = i;
      break;
    }
  }

  if (loa == 0)  *iq = 0;
  else
  {
    *z0 = zi;
    *x0 = xi;
    *y0 = yi;
  }

}


/**********************************************************************/
/**********************************************************************/


void compute_initial_parameters (double z[], double r[], double am[], double bm[],
     double *z0, double *x0, double *y0, int *iq, int *jq, int ip, int jp)

{
  int    il, jl, ijp, icheck, i, j, l, loa, lob, loc;
  double tal, cph, sph, z1, r1, z2, r2, u0, v0;
  double zi, xi, yi;

  /*  set some variables  */

  tal     = tan(ray.alpha);
  cph     = cos(ray.phi);
  sph     = sin(ray.phi);

  il  = (ip-1)/2;
  jl  = (jp-1)/2;
  ijp = ip*jp;

  zi  = ray.zq;
  xi  = ray.xq;
  yi  = ray.yq;

  loa    = 0;
  lob    = 0;
  loc    = 0;

  /*  check if point (ray.zq, ray.rq) is beyond the left boundary  */

  icheck = 0;
  for (i = 1; i < ip; ++i)
  {
    z1 = z[i] - ray.zq;
    r1 = r[i] - ray.rq;
    z2 = z[i+1] - ray.zq;
    r2 = r[i+1] - ray.rq;
    if ((z1*r2 - z2*r1) > 0.0)
    {
      icheck = 1;
      break;
    }
  }

  /*  set the intersection point between ray and the left boundary  */

  if (icheck == 0)
  {
    *jq = 1;
    for (i = 1; i <= il; ++i)
    {
      l   = (i-1)*2 + 1;
      loa = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
            z[l], r[l], z[l+1], r[l+1]);
      if (loa)
      {
        *iq = i;
        break;
      }

      l   = (i-1)*2 + 2;
      loa = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
            z[l], r[l], z[l+1], r[l+1]);
      if (loa)
      {
        *iq = i;
        break;
      }
    }
  }

  /*  check if point (ray.zq, ray.rq) is beyond the right boundary  */

  if (loa == 0)
  {
    icheck = 0;
    for (i = ijp-ip+1; i < ijp; ++i)
    {
      z1 = z[i] - ray.zq;
      r1 = r[i] - ray.rq;
      z2 = z[i+1] - ray.zq;
      r2 = r[i+1] - ray.rq;
      if ((z1*r2 - z2*r1) <= 0.0)
      {
        icheck = 1;
        break;
      }
    }

    /*  set the intersection point between ray and the right boundary  */

    if (icheck == 0)
    {
      *jq = jl;
      for (i = 1; i <= il; ++i)
      {
        l   = (ijp-ip) + (i-1)*2 + 1;
        lob = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+1], r[l+1]);
        if (lob)
        {
          *iq = i;
          break;
        }

        l   = (ijp-ip) + (i-1)*2 + 2;
        lob = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+1], r[l+1]);
        if (lob)
        {
          *iq = i;
          break;
        }
      }
    }
  }

  /*  check if point (ray.zq, ray.rq) is beyond the outer boundary  */

  if (loa ==0 && lob == 0)
  {
    icheck = 0;
    for (i = 1; i < ijp-2*ip; i += ip)
    {
      z1 = z[i] - ray.zq;
      r1 = r[i] - ray.rq;
      z2 = z[i+ip] - ray.zq;
      r2 = r[i+ip] - ray.rq;
      if ((z1*r2 - z2*r1) <= 0.0)
      {
        icheck = 1;
        break;
      }
    }

    /*  set the intersection point between ray and the outer boundary  */

    if (icheck == 0)
    {
      *iq = 1;
      for (j = 1; j <= jl; ++j)
      {
        l   = 2*(j-1)*ip + 1;
        loc = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+ele.ip], r[l+ele.ip]);
        if (loc)
        {
          *jq = j;
          break;
        }

        l   = (2*(j-1) + 1)*ip + 1;
        loc = set_intersection_point (&zi, &xi, &yi, tal, cph, sph,
              z[l], r[l], z[l+ele.ip], r[l+ele.ip]);
        if (loc)
        {
          *jq = j;
          break;
        }
      }
    }
  }

  /*  if (ray.zq, ray.rq) is inside mesh, set iq and jq  */

  if (loa == 0 && lob == 0 && loc == 0)
  {
    for (i = 1; i <= il; ++i)
    for (j = 1; j <= jl; ++j)
    {
      set_mapping_coefficients_for_one_element (am, bm, i, j, il);
      transfer_z_and_r_to_u_and_v (&u0, &v0);
      if (fabs(u0) < 1.0001 && fabs(v0) < 1.0001)
      {
        *iq = i;
        *jq = j;
      }
    }
  }

  /*  set z0, x0 and y0  */

  *z0 = zi;
  *x0 = xi;
  *y0 = yi;

}


/**********************************************************************/
/**********************************************************************/


/*  set_intersection_point for setting coordinates of the intersection  */
/*  point between point (zq, xq, yq) and the line (z1, r1) - (z2, r2)   */


int set_intersection_point (double *zi, double *xi, double *yi, double tal,
     double cph, double sph, double z1, double r1, double z2, double r2)

{
  int    lo0;
  double zzq, x, y, r, tg, xy, zr1, a, b, c, d, zs1, zs2;

  /*  initialise lo0 to zero  */

  lo0 = 0;

  /*  when z1 = z2 and the intersection point is in the range  */
  /*  between r1 and r2, set lo0 = 1                           */

  if (fabs(z1-z2) < 1.e-10)
  {
    zzq = z1 - ray.zq;
    x   = ray.xq + zzq*tal*cph;
    y   = ray.yq + zzq*tal*sph;
    r   = sqrt(x*x + y*y);

    if ((r-r1)*(r-r2) <= 0.0)
    {
      *zi = z1;
      *xi = x;
      *yi = y;
      lo0 = 1;
    }
  }

  /*  if the intersection point is in the range between z1 and z2, set lo0 = 1  */

  else
  {
    tg  = (r2-r1) / (z2-z1);
    xy  = ray.xq*cph + ray.yq*sph;
    zr1 = z1*tg - r1;
    a   = tal*tal - tg*tg;
    b   = 2.0 * (tal*(-ray.zq*tal+xy) + tg*zr1);
    c   = ray.rq*ray.rq + ray.zq*tal*(tal-2.0*xy) - zr1*zr1;
    d   = b*b - 4.*a*c;
    if (d >= 0.0)
    {
      zs1 = 0.5*(-b+sqrt(d)) / a;
      zs2 = 0.5*(-b-sqrt(d)) / a;
      if ((zs1-z1)*(zs1-z2) <= 0.0)
      {
        zzq     = zs1 - ray.zq;
        *xi = ray.xq + zzq * tal * cph;
        *yi = ray.yq + zzq * tal * sph;
        *zi  = zs1;
        lo0     = 1;
      }
      else if ((zs2-z1)*(zs2-z2) <= 0.0)
      {
        zzq = zs2 - ray.zq;
        *xi = ray.xq + zzq * tal * cph;
        *yi = ray.yq + zzq * tal * sph;
        *zi = zs2;
        lo0 = 1;
      }
    }
  }

  return lo0;

}


/**********************************************************************/
/**********************************************************************/


void set_potential_vrel (void)

{
  int i, ipjp;

  /* convert ele.v[] to ele.vrel[] with the relativistic correction */

  /* set cathode potential vcat */

  if (param.el == 0)  ele.vcat = ele.v[2*param.it[1][1]-1];

  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  ele.vrel[i] = (ele.v[i]-ele.vcat)*(1.0 + param.eps0*(ele.v[i]-ele.vcat));

}



/**********************************************************************/
/**********************************************************************/


             /* Step 2 - Compute the Trajectories */


void compute_trajectories(void)

{

  printf("\nComputing Trajectories\n");
  if (param.el == 0)
    set_initial_trajectory_conditions();

  compute_trajectories_using_rk_method();

  write_out_computed_trajectories();

}


/**********************************************************************/
/**********************************************************************/


/* set_initial_trajectory_conditions for setting the initial conditions */
/* of trajectories to be plotted                                        */

void set_initial_trajectory_conditions(void)

{
  int    i, j, k, m, l, n, ip1, *nq, lt, ltimax;
  double seml, ff, dz, dr, dl, dlc, theta, phi, st1, st2, energym;
  double *uq, *vq, *sint;

  ltimax = 0;
  for (lt = 1; lt <= ray.nt; ++lt)
  if (ltimax < ray.lti[lt]) ltimax = ray.lti[lt];

  nq   = new_int_vector (0, ltimax+2);
  uq   = new_double_vector (0, ltimax+2);
  vq   = new_double_vector (0, ltimax+2);
  sint = new_double_vector (0, ltimax+2);

  /* read maximum initial arc length on the cathode */

  set_arc_length_array();

  read_minimum_initial_arc_length();

  read_maximum_initial_arc_length();

  for (lt = 1; lt <= ray.nt; ++lt)
  if (ray.arcmin[lt] > 0.0)
  {
    if (lt == 1) ray.lti[lt] += 1;
    else if (ray.arcmin[lt] > ray.arcmax[lt-1]) ray.lti[lt] += 1;
  }

  /* set sem = cumulative lengths on cathode */

  set_cumulative_lengths_on_cathode();

  /* loop for the vertical direction along the cathode            */
  /* to set the (z, x, y) coordinates of the initial trajectories */

  n = 0;
  for (lt = 1; lt <= ray.nt; ++lt)
  {
    l = 0;
    if (ray.arcmin[lt] == 0.0) seml = ray.dsem[lt];
    else
    {
      if (lt == 1) seml = ray.arcmin[lt];
      else if (ray.arcmin[lt] > ray.arcmax[lt-1]) seml = ray.arcmin[lt];
           else seml = ray.arcmin[lt] + ray.dsem[lt];
    }

    ip1  = ele.ip - 1;
    for (i = ip1; i >= 1; --i)
    {
      k  = (int)((i+1)/2);
      while (seml >= ray.sem[i+1] && seml <= 1.0001*ray.sem[i])
      {
        ++l;
        ff = (seml-ray.sem[i+1])/(ray.sem[i]-ray.sem[i+1]);
        uq[l] = -0.9;
        vq[l] = (i == k+k) ? -1.0+ff : ff;
        if (vq[l] > 1.0001)
        {
          --l;
          break;
        }
        nq[l] = k;

        dz = ele.z[i] - ele.z[i+1];
        dr = ele.r[i] - ele.r[i+1];
        dl = sqrt(dz*dz + dr*dr);

        if (ele.rcc[i] == 0.0) sint[l] = -dz/dl;
        else
        {
          theta = -atan2(dz, dr);
          dlc   = ele.rcc[i]*ele.rcc[i] - 0.25*dl*dl;
          if (dlc < 0.0)  error_message ("Cathode radius of curvature too small");
          else  dlc = sqrt(dlc);
          phi   = atan2(0.5*dl, dlc);
          st1   = sin(theta-phi);
          st2   = sin(theta+phi);
          sint[l] = (1.0-ff)*st1 + ff*st2;
        }
        if (l >= ray.lti[lt]) break;
        seml += ray.dsem[lt];
      }
      if (l >= ray.lti[lt]) break;
    }

    for (l = 1; l <= ray.lti[lt]; ++l)
    {
      /* set initial energies */

      for (i = 1; i <= ray.ne; ++i)
      {
        energym = ray.eitmin + (double)(i-1)*ray.de;

        /* set initial angles */

        if (energym == 0.0)
        {
          ++n;
          ray.nq0[n]    = nq[l];
          ray.uq0[n]    = uq[l];
          ray.vq0[n]    = vq[l];
          ray.sint[n]   = sint[l];

          ray.energy[n] = 0.0;
          ray.anglex[n] = 0.0;
          ray.angley[n] = 0.0;
        }
        else
        for (j = 1; j <= ray.nal; ++j)
        for (m = 1; m <= ray.nph; ++m)
        {
          ++n;
          ray.nq0[n]   = nq[l];
          ray.uq0[n]   = uq[l];
          ray.vq0[n]   = vq[l];
          ray.sint[n]  = sint[l];

          ray.energy[n] = energym;
          ray.anglex[n] = ray.alitmin + (double)(j-1)*ray.dal;
          ray.angley[n] = ray.phitmin + (double)(m-1)*ray.dph;
        }
      }
    }

  }

  ray.nti = n;
  if (ray.nti > (int)arrd.lmax)
    error_message ("Too many trajectories specified");

  delete_int_vector (nq, 0);
  delete_double_vector (uq, 0);
  delete_double_vector (vq, 0);
  delete_double_vector (sint, 0);

}


/**********************************************************************/
/**********************************************************************/


void set_arc_length_array(void)

{
  int    i, ia, ib, k, ip1, ic, ic0;
  double wid, warc = 0.0;

  /* loop for each semi-element on the cathode */

  ip1  = ele.ip - 1;
  ic0 = ip1*param.kt;
  ic  = ic0;

  param.arc[ic0+1] = 0.0;

  for (i = ip1; i >= 1; --i)
  {
    ia = i + 1;
    ib = i;
    wid = calculate_line_length(ele.z[ia], ele.r[ia], ele.z[ib], ele.r[ib])
        / (double)param.kt;

    for (k = 1; k <= param.kt; ++k)
    {
      warc  += wid;
      param.arc[ic] = warc;
      --ic;
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/* read_minimum_initial_arc_length for reading minimum radius value */
/* of initial trajectories to be plotted                            */

void read_minimum_initial_arc_length(void)

{
  int    i, i1, nread, nindex;
  char   ctest0[133], ctest[133];
  int    nvalues, n;
  double value[5];

  /* find a line starting with "minimum arc length" on ics_file */

  ray.arcmin[1] = 0.0;
  n = 0;
  while (fgets (ctest0, 132, ics_file) != NULL)
  {
    reset_ctest (ctest, ctest0, 132);
    if (strlen(ctest) == 0) continue;
    if (check_keyword1 (ctest, 2, 7))  continue;
    if (check_keyword1 (ctest, 1, 1))
    {
      ++n;
      nindex = 0;
      nvalues = 0;
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (ctest+18+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
      if (nvalues != 1)
        error_message("MINIMUM ARC LENGTH should be specified by one value");

      ray.arcmin[n] = (param.units == 'm') ? 1.e-3*value[1] : 1.e-6*value[1];
    }
  }
  if (n > 1 && n != ray.nt)
    error_message ("Number of ARCMIN not equal to number of ray starting regions");

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* read_maximum_initial_arc_length for reading maximum radius value */
/* of initial trajectories to be plotted                            */

void read_maximum_initial_arc_length(void)

{
  int    i, i1, nread, nindex;
  char   ctest0[133], ctest[133];
  int    nvalues, n;
  double value[5];

  /* find a line starting with "maximum arc length" */

  n = 0;
  while (fgets (ctest0, 132, ics_file) != NULL)
  {
    reset_ctest (ctest, ctest0, 132);
    if (strlen(ctest) == 0) continue;
    if (check_keyword1 (ctest, 1, 1))  continue;
    if (check_keyword1 (ctest, 3, 7))  continue;
    if (check_keyword1 (ctest, 2, 2))
    {
      ++n;
      nindex = 0;
      nvalues = 0;
      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (ctest+18+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
      if (nvalues != 1)
        error_message("MAXIMUM ARC LENGTH should be specified by one value");

      ray.arcmax[n] = (param.units == 'm') ? 1.e-3*value[1] : 1.e-6*value[1];
    }
  }
  if (n > 1 && n != ray.nt)
    error_message ("Number of ARCMAX not equal to number of ray starting regions");

  rewind (ics_file);

}


/**********************************************************************/
/**********************************************************************/


/* set_cumulative_lengths_on_cathode for setting the cumulative        */
/* lengths for each mesh line and the distance between two trajctories */

void set_cumulative_lengths_on_cathode(void)

{
  int    i, ip1, k, n, nlti;
  double darc;

  /* set ray.sem[] = cumulative lengths for each mesh line along cathode */

  ip1 = ele.ip - 1;
  ray.sem[ele.ip] = 0.0;
  for (i = ip1; i >= 1; --i)
  {
    k   = i*param.kt;
    darc = param.kt*(param.arc[k-1]-param.arc[k]);
    ray.sem[i] = ray.sem[i+1] + darc;
  }

  /* set ray.dsem = width of ray tube */

  for (n = 1; n <= ray.nt; ++n)
  {
    if (ray.arcmin[n] > 0.0)
    {
      if (n == 0) nlti = ray.lti[n] - 1;
      else if (ray.arcmin[n] > ray.arcmax[n-1]) nlti = ray.lti[n] - 1;
           else nlti = ray.lti[n];
    }
    else nlti = ray.lti[n];
    ray.dsem[n] = (ray.arcmax[n]-ray.arcmin[n])/(double)nlti;
  }

}


/**********************************************************************/
/**********************************************************************/


double calculate_line_length (double x1, double y1, double x2, double y2)

{
  double length, dx, dy;

  dx = x2 - x1;
  dy = y2 - y1;
  length = sqrt (dx*dx + dy*dy);
  return length;

}


/**********************************************************************/
/**********************************************************************/


/* compute_trajectories_using_rk_method for computing trajectories */
/* using the Runge-Kutta method                                    */

void compute_trajectories_using_rk_method(void)

{
  int    n;
  double zrx[3];

  /* initialize output energies to a negative value */

  for (n = 1; n <= ray.nti; ++n)  ray.energyt[n] = -1.0;

  /* loops for each initial position, energy and angle */

  printf("\n");
  for (n = 1; n <= ray.nti; ++n)
  {

    set_initial_conditions_of_one_trajectory(n);

    if (ray.init)
    {
      printf("Computing trajectories by Runge-Kutta method (No. %3ld)\r", n);
      fflush(stdout);

      compute_one_trajectory_by_rk_method(ray.energy[n], n);

    }
  }
  printf("\n");

  /* write the end sign on ray_file */

  zrx[1] = -1.e8;
  zrx[2] = -1.e8;
  ++ray.itstep;
  direct_access_write (ray_file, ray.itstep, ray.recl, zrx, 1, 2);

}


/**********************************************************************/
/**********************************************************************/


/* set_initial_conditions_of_one_trajectory for setting initial coordinates */
/* and velocity components for one trajectory                               */

void set_initial_conditions_of_one_trajectory(int n)

{
  int    imeshe, iflag;
  int    k;
  double uq, vq, vi, vdot, vedot;
  double sthl, cthl, al0, sal0, cal0, ph0, sph0, cph0;
  double vedot_n, vedot_t, vedot_c, v_n, v_t, v_c, dz, dr, h, d, d_t, d_c, t;

  /* case for electron source */

  if (param.el == 0)
  {

    /* set coordinates ray.zq and ray.rq from uq0[l], vq0[l] and nq0[l] */

    set_mapping_coefficients_for_one_element
     (ele.amap, ele.bmap, ray.nq0[n], 1, ele.il);

    uq = -1.0;
    vq = ray.vq0[n];

    ray.zq = map.a0+(map.a1+map.a3*vq+(map.a4+map.a6*vq)*uq)*uq
           + (map.a2+(map.a5+(map.a7+map.a8*uq)*uq)*vq)*vq;
    ray.rq = map.b0+(map.b1+map.b3*vq+(map.b4+map.b6*vq)*uq)*uq
           + (map.b2+(map.b5+(map.b7+map.b8*uq)*uq)*vq)*vq;

    ray.zrint[1] = ray.zq;
    ray.zrint[2] = ray.rq;

    uq = ray.uq0[n];
    vq = ray.vq0[n];

    ray.zq = map.a0+(map.a1+map.a3*vq+(map.a4+map.a6*vq)*uq)*uq
           + (map.a2+(map.a5+(map.a7+map.a8*uq)*uq)*vq)*vq;
    ray.rq = map.b0+(map.b1+map.b3*vq+(map.b4+map.b6*vq)*uq)*uq
           + (map.b2+(map.b5+(map.b7+map.b8*uq)*uq)*vq)*vq;
    ray.xq = ray.rq;
    ray.yq = 0.0;
    ray.thq = 0.0;

    /* set zdi, xdi and ydi according to the initial angle */

    sthl = ray.sint[n];
    cthl = sqrt(1.0 - sthl*sthl);

    al0  = ray.anglex[n]*constant.pi/180.;
    sal0 = sin(al0);
    cal0 = cos(al0);
    ph0  = ray.angley[n]*constant.pi/180.;
    sph0 = sin(ph0);
    cph0 = cos(ph0);

    v_n        = cal0;       /* normal component */
    v_t        = sal0*cph0;  /* tangential component */
    v_c        = sal0*sph0;  /* circumferential component */
    ray.zdi[n] = v_n*cthl - v_t*sthl;
    ray.xdi[n] = v_n*sthl + v_t*cthl;
    ray.ydi[n] = v_c;

    /* set initial velocity components */

    /* for the region inside electrodes or dielectrics, set ray.init = 0 */

    if (ele.iflag[ray.nq0[n]] >= 10)  ray.init = 0;

    /* for the region outside emission region on the cathode, set ray.init = 0 */

    else
    {
      if (param.lmis == 'y') iflag = 1;
      else
      {
        iflag = 0;
        for (k = 1; k <= param.num; ++k)
        {
          if (ray.nq0[n] >= param.it[k][1] && ray.nq0[n] <= param.it[k][2])
          {
            iflag = 1;
            break;
          }
          if (ray.nq0[n] == param.it[k][1]-1 && vq < -0.995)
          {
            iflag = 1;
            break;
          }
        }
      }

      /* for the region in free space, set the initial conditions */


      if (iflag)
      {
        imeshe = compute_field_components
                 (ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                  &ele.sl, &ele.uq, &ele.vq, ray.nq0[n], 1, ele.il, 1.0);

        vi = ele.vi + ray.energy[n]*cal0;
        if (vi >= 0.0 && imeshe == 1)
        {
          ray.init = 1;

          if (ray.energy[n] == 0.0) /* case for zero initial energy */
          {
            vdot      = sqrt(2.0*param.eta*ele.vi);
            ray.zdotq = vdot*cthl;
            ray.xdotq = vdot*sthl;
            ray.ydotq = 0.0;
            ray.zdi[n] = ray.zdotq;
            ray.xdi[n] = ray.xdotq;
            ray.ydi[n] = ray.ydotq;
          }
          else /* case for non-zero initial energy */
          {

            /* calculate initial velocity components in n, t and c direction */

            vedot   = sqrt(2.0*param.eta*ray.energy[n]);
            vedot_n = vedot*cal0;
            vedot_t = vedot*sal0*cph0;
            vedot_c = vedot*sal0*sph0;

            /* set parameters for the initial position at 0.1*mesh length */

            k  = 2*ray.nq0[n];       /* number of mesh points on surface */
            dz = ele.z[k+ele.ip] - ele.z[k];
            dr = ele.r[k+ele.ip] - ele.r[k];
            h  = sqrt(dz*dz+dr*dr);  /* mesh length */
            d  = 0.1*h;              /* distance of initial position to cathode */

            /* set t = time from cathode to the distance d */

            if (ele.vi == 0.0) t = d/vedot_n;
            else if (ele.vi > 0.0)
              t = d*(-vedot_n+sqrt(vedot_n*vedot_n+2.*param.eta*ele.vi))/(param.eta*ele.vi);
            else
              t = d*(-vedot_n-sqrt(vedot_n*vedot_n+2.*param.eta*ele.vi))/(param.eta*ele.vi);

            /* set new initial velocity components in the z, x and y directions */

            vedot_n += t*param.eta*ele.vi/d; /* new velocity in n direction */

            ray.zdotq = vedot_n*cthl - vedot_t*sthl;
            ray.xdotq = vedot_n*sthl + vedot_t*cthl;
            ray.ydotq = vedot_c;

            /* modify ray position (ray.zq, ray.rq) due to initial energy */

            d_t = vedot_t*t;  /* diviation in the tangential direction */
            d_c = vedot_c*t;  /* diviation in the circumferential direction */

            ray.zq -= d_t*sthl;
            ray.xq += d_t*cthl;
            ray.yq  = d_c;
            ray.rq  = sqrt(ray.xq*ray.xq+ray.yq*ray.yq);
            ray.thq = (ray.xq==0.0 && ray.yq==0.0) ? 0.0 : arctan2(ray.yq, ray.xq);
          }
        }
        else  ray.init = 0;
      }
      else  ray.init = 0;
    }

    /* store initial conditions in arrays dv, xqi, yqi, zqi, xdi, ydi, zdi */

    ray.dv[n]  = ray.energy[n];
    ray.zqi[n] = ray.zrint[1];
    ray.xqi[n] = ray.zrint[2];
    ray.yqi[n] = 0.0;

    /* set some appropriate parameters */

    ele.iq    = ray.nq0[n];
    ele.jq    = 1;
    mag.iq    = mag.il;
    mag.jq    = 1;
    if (param.m && mag.iaxb == 0)
    {
      mag.iq    = mag.il;
      mag.jq    = 1;
    }
  }

  /* case for electrostatic lens */

  else
  {
    ray.zrint[1] = ray.zct[n];
    ray.zrint[2] = ray.rct[n];

    ray.zq = ray.zqi[n];
    ray.xq = ray.xqi[n];
    ray.yq = ray.yqi[n];
    ray.thq = arctan2(ray.yq, ray.xq);

    ray.zdotq = ray.zdi[n];
    ray.xdotq = ray.xdi[n];
    ray.ydotq = ray.ydi[n];

    ele.iq = ele.iqi[n];
    ele.jq = ele.jqi[n];
    if (param.m && mag.iaxb == 0)
    {
      mag.iq = mag.iqi[n];
      mag.jq = mag.iqi[n];
    }
    else  ray.init = 1;
  }

}


/**********************************************************************/
/**********************************************************************/


void set_mapping_coefficients_for_one_element(double amap[], double bmap[],
     int i, int j, int il)

{
  int k;

  k = 9*((j-1)*(il+1)+i-1) + 1;

  map.a0 = amap[k];
  map.a1 = amap[k+1];
  map.a2 = amap[k+2];
  map.a3 = amap[k+3];
  map.a4 = amap[k+4];
  map.a5 = amap[k+5];
  map.a6 = amap[k+6];
  map.a7 = amap[k+7];
  map.a8 = amap[k+8];

  map.b0 = bmap[k];
  map.b1 = bmap[k+1];
  map.b2 = bmap[k+2];
  map.b3 = bmap[k+3];
  map.b4 = bmap[k+4];
  map.b5 = bmap[k+5];
  map.b6 = bmap[k+6];
  map.b7 = bmap[k+7];
  map.b8 = bmap[k+8];

}


/**********************************************************************/
/**********************************************************************/


/* compute_field_components for computing the components          */
/* of either electrostatic fields or magnetic fields according to */
/* the arguments specified                                        */


int compute_field_components(double v[], double duv[], double amap[],
    double bmap[], int iflag[], char fflag[], double *sl, double *uq,
    double *vq, int iq, int jq, int il, double coef)

{
  int    imesh;
  int    jq0;
  double dl1, dl2, u0, v0, vi, ez, er, ezz, err, ezr, rqabs, rq0, rq2;
  double h, r1, r2, u1, u2, v1, v2, ez1, er1, ez2, er2, ezz1, ezz2, err1, err2,
         ezr1, ezr2, mez1, mez2, mer1, mer2, mezz1, mezz2, merr1, merr2,
         mezr1, mezr2, r1s, r2s, r1t, r2t, r12, r2s1s;

  /* set mapping coefficients a and b */

  set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il);

  /* set sl = minimum mesh length */

  dl1     = 2.0*sqrt(map.a1*map.a1 + map.b1*map.b1);
  dl2     = 2.0*sqrt(map.a2*map.a2 + map.b2*map.b2);
  *sl  = (dl1 < dl2) ? dl1 : dl2;

  /* transfer coordinates (z and r) in physical space to (u and v) */
  /* on mapping plane                                              */

  transfer_z_and_r_to_u_and_v(&u0, &v0);
  *uq = u0;
  *vq = v0;

  /* if point (zq, rq) is outside element (iq, jq), set imesh = 0 */

  if (fabs(u0) > 1.0001 || fabs(v0) > 1.0001)  imesh = 0;

  /* if point (zq, rq) is inside element (iq, jq), compute field */
  /* and set itest = 1                                           */

  else
  {
    if (fflag[(jq-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
       (duv, v, amap, bmap, iflag, fflag, iq, jq, il);

    compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr,
        v, amap, bmap, duv, u0, v0, coef, iq, jq, il);

    if (coef == 1.0)
    {
      ele.vi  = vi;
      ele.ez  = ez;
      ele.er  = er;
      ele.ezz = ezz;
      ele.err = err;
      ele.ezr = ezr;
    }
    else
    {
      mag.vi  = vi;
      if (mag.ksv == 1)
      {
        mag.ez  = ez;
        mag.er  = er;
        mag.ezz = ezz;
        mag.err = err;
        mag.ezr = ezr;
      }
      else
      {
        rqabs = fabs(ray.rq);

        if (iq == mag.il)
        {
          rq0 = ray.rq;

          h   = mag.r[(jq+jq-2)*mag.ip+iq+iq-1];
          r1  = 0.01*h;

          if (rqabs < r1)
          {
            ray.rq = r1;
            transfer_z_and_r_to_u_and_v (&u1, &v1);
            jq0 = jq;
            if (u1 > 1.0001)
            {
              jq0 = jq + 1;
              set_mapping_coefficients_for_one_element (amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v (&u1, &v1);
              if (fflag[(jq0-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
                 (duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            if (u1 < -1.0001)
            {
              jq0 = jq - 1;
              set_mapping_coefficients_for_one_element (amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v (&u1, &v1);
              if (fflag[(jq0-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
                 (duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            compute_potential_and_field(&vi, &ez1, &er1, &ezz1, &err1, &ezr1,
              v, amap, bmap, duv, u1, v1, coef, iq, jq0, il);

            r2     = 2.0*r1;
            ray.rq = r2;
            transfer_z_and_r_to_u_and_v (&u2, &v2);
            jq0 = jq;
            if (u2 > 1.0001)
            {
              jq0 = jq + 1;
              set_mapping_coefficients_for_one_element (amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v (&u2, &v2);
              if (fflag[(jq0-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
                 (duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            if (u2 < -1.0001)
            {
              jq0 = jq - 1;
              set_mapping_coefficients_for_one_element (amap, bmap, iq, jq0, il);
              transfer_z_and_r_to_u_and_v (&u2, &v2);
              if (fflag[(jq0-1)*il+iq] == '0')  set_potential_derivatives_to_u_v
                 (duv, v, amap, bmap, iflag, fflag, iq, jq0, il);
            }
            compute_potential_and_field(&vi, &ez2, &er2, &ezz2, &err2, &ezr2,
              v, amap, bmap, duv, u2, v2, coef, iq, jq0, il);

            mez1  = er1/(coef*r1);
            mer1  = -ez1/(coef*r1);
            mez2  = er2/(coef*r2);
            mer2  = -ez2/(coef*r2);
            mezz1 = ezr1/(coef*r1);
            mezz2 = ezr2/(coef*r2);
            merr1 = -(ezr1-ez1/r1)/(coef*r1);
            merr2 = -(ezr2-ez2/r2)/(coef*r2);
            mezr1 = -ezz1/(coef*r1);
            mezr2 = -ezz2/(coef*r2);

            r1s   = r1*r1;
            r2s   = r2*r2;
            r1t   = r1*r1s;
            r2t   = r2*r2s;
            r12   = r1*r2;
            r2s1s = r2s - r1s;

            ray.rq = rq0;
            rq2    = rq0*rq0;
            mag.ez  = (mez1*r2s-mez2*r1s)/r2s1s - (mez1-mez2)*rq2/r2s1s;
            mag.er  = (-(mer2*r1t-mer1*r2t)
                    + (mer2*r1-mer1*r2)*rq2)*rqabs/(r12*r2s1s);
            mag.ezz = (mezz1*r2s-mezz2*r1s)/r2s1s - (mezz1-mezz2)*rq2/r2s1s;
            mag.err = (merr1*r2s-merr2*r1s)/r2s1s - (merr1-merr2)*rq2/r2s1s;
            mag.ezr = (-(mezr2*r1t-mezr1*r2t)
                    + (mezr2*r1-mezr1*r2)*rq2)*rqabs/(r12*r2s1s);
          }
          else
          {
            mag.ez  = er/(coef*rqabs);
            mag.er  = -ez/(coef*rqabs);
            mag.ezz = ezr/(coef*rqabs);
            mag.err = -(ezr-ez/rqabs)/(coef*rqabs);
            mag.ezr = -ezz/(coef*rqabs);
          }
        }
        else
        {
          mag.ez  = er/(coef*rqabs);
          mag.er  = -ez/(coef*rqabs);
          mag.ezz = ezr/(coef*rqabs);
          mag.err = -(ezr-ez/rqabs)/(coef*rqabs);
          mag.ezr = -ezz/(coef*rqabs);
        }
      }
    }
    imesh = 1;
  }

  return imesh;

}


/**********************************************************************/
/**********************************************************************/


/* transfer_z_and_r_to_u_and_v for transferring coordinates (z, r) */
/* in phisical space to (u, v) on mapping plane                    */


void transfer_z_and_r_to_u_and_v(double *uq, double *vq)

{
  double za0, rb0, c0, z, r, u0, v0, u, v, dz, dr, fz, fr, gz, gr, cj;
  int    n;

  /* initialise u0 and v0 */

  za0 = ray.zq - map.a0;
  rb0 = fabs(ray.rq) - map.b0;
  c0  = map.a1*map.b2 - map.a2*map.b1;
  u0  = (map.b2*za0 - map.a2*rb0)/c0;
  v0  = (map.a1*rb0 - map.b1*za0)/c0;

  /* find u and v using newton's iteration method */

  n = 0;
  do
  {
    z = map.a0+(map.a1+map.a3*v0+(map.a4+map.a6*v0)*u0)*u0
      + (map.a2+(map.a5+(map.a7+map.a8*u0)*u0)*v0)*v0;
    r = map.b0+(map.b1+map.b3*v0+(map.b4+map.b6*v0)*u0)*u0
      + (map.b2+(map.b5+(map.b7+map.b8*u0)*u0)*v0)*v0;

    dz = z - ray.zq;
    dr = r - ray.rq;

    fz = map.b2 + (map.b3+map.b6*u0)*u0
       + 2.*(map.b5+(map.b7+map.b8*u0)*u0)*v0;
    fr = map.a2 + (map.a3+map.a6*u0)*u0
       + 2.*(map.a5+(map.a7+map.a8*u0)*u0)*v0;
    gz = map.b1 + (map.b3+map.b7*v0)*v0
       + 2.*(map.b4+(map.b6+map.b8*v0)*v0)*u0;
    gr = map.a1 + (map.a3+map.a7*v0)*v0
       + 2.*(map.a4+(map.a6+map.a8*v0)*v0)*u0;

    cj = fz*gr - fr*gz;
    if (cj == 0.0)  break;
    fz = fz/cj;
    fr = -fr/cj;
    gz = -gz/cj;
    gr = gr/cj;

    u = u0 - (fz*dz + fr*dr);
    v = v0 - (gz*dz + gr*dr);

    if (fabs(u-u0) < 1.e-5 && fabs(v-v0) < 1.e-5) break;
    if (++n > 500) break;

    u0 = u;
    v0 = v;
  } while(1);

  *uq = u;
  *vq = v;

}


/**********************************************************************/
/**********************************************************************/


/* set_potential_derivatives_to_u_v for setting derivatives of potential */
/* to u and v at the nodes of element (iq, jq)                           */


void set_potential_derivatives_to_u_v(double duv[], double v[], double amap[],
     double bmap[], int iflag[], char fflag[], int iq, int jq, int il)

{
  int    ip, k, l, m, kk;
  int    lo0, lo1, lo2, lo3, lo4;
  double uvc[9], uvv[9], uvm[5];

  /* set some constants */

  ip = il + il + 1;
  k  = (jq-1)*il + iq;
  kk = 2*(jq-1)*ip + iq + iq - 1;
  l  = 16 * (k-1);
  fflag[k] = '1';

  /* if this element is not the electrode (i.e. ieie[k] != 10), */
  /* compute the derivatives                                    */

  if (iflag[k] < 10)
  {

    /* set some logical parameters */

    lo0 = (iq == il) ? 1 : 0;
    lo1 = (iflag[k] == 1 || iflag[k] == 4 || iflag[k] == 7) ? 1 : 0;
    lo2 = (iflag[k] == 2 || iflag[k] == 5 || iflag[k] == 8) ? 1 : 0;
    lo3 = (iflag[k] == 3 || iflag[k] == 4 || iflag[k] == 5) ? 1 : 0;
    lo4 = (iflag[k] == 6 || iflag[k] == 7 || iflag[k] == 8) ? 1 : 0;

    /* compute the cross term derivatives at 8 nodes of the element */
    /* using bi-quadratic potential function                        */

    compute_cross_term_derivatives(uvc, v, kk, il);

    /* compute the derivatives at 4 vertices of the element */

    compute_derivatives_at_vertices
    (uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4);

    /* compute the derivatives at 4 middle nodes of the element */

    compute_derivatives_at_middle_nodes
    (uvm, uvv, uvc, v, amap, bmap, kk, iq, jq, il, lo0, lo1, lo2, lo3, lo4);

    /* store the derivatives in array duv */

    for (m = 1; m <= 8; ++m) duv[l+m]    = uvv[m];
    for (m = 1; m <= 4; ++m) duv[l+m+8]  = uvm[m];
    for (m = 1; m <= 4; ++m) duv[l+m+12] = uvc[m];
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_cross_term_derivatives for computing the cross term */
/* derivatives at 8 nodes of element (iq, jq)                  */


void compute_cross_term_derivatives(double uvc[], double v[], int k, int il)

{

  int    m, n, ip;
  double v1, v2, v3, v4, v5, v6, v7, v8, v9;

  /*  set integers m and n  */

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  /*  set potential values at 9 nodes  */

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v5 = v[m+1];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  /*  compute the cross term derivatives  */

  uvc[1] = - 2.25*v1 + 3.0*v2 - 0.75*v3 + 3.0*v4 - 4.0*v5 +     v6
           - 0.75*v7 +     v8 - 0.25*v9;
  uvc[2] =   0.75*v1 - 3.0*v2 + 2.25*v3 -     v4 + 4.0*v5 - 3.0*v6
           + 0.25*v7 -     v8 + 0.75*v9;
  uvc[3] =   0.75*v1 -     v2 + 0.25*v3 - 3.0*v4 + 4.0*v5 -     v6
           + 2.25*v7 - 3.0*v8 + 0.75*v9;
  uvc[4] = - 0.25*v1 +     v2 - 0.75*v3 +     v4 - 4.0*v5 + 3.0*v6
           - 0.75*v7 + 3.0*v8 - 2.25*v9;
  uvc[5] =  0.75*(v3-v1) - v6 + v4 + 0.25*(v9-v7);
  uvc[6] = -0.25*(v3-v9) + v2 - v8 - 0.75*(v1-v7);
  uvc[7] = -0.25*(v3-v1) + v6 - v4 - 0.75*(v9-v7);
  uvc[8] =  0.75*(v3-v9) - v2 + v8 + 0.25*(v1-v7);

}


/**********************************************************************/
/**********************************************************************/


/* compute_derivatives_at_vertices for computing the */
/* derivatives at 4 vertices of element (iq, jq)     */


void compute_derivatives_at_vertices(double uvv[], double uvc[], double v[],
     double amap[], double bmap[], int k, int iq, int jq, int il,
     int lo0, int lo1, int lo2, int lo3, int lo4)

{
  int    l, m, n, ip;
  double s[65], a[26], ai1[26], ai2[26], ai3[26], ai4[26], p[26];
  double t1b, t2b, t1d, t2d, t1, t2, t3, pai0,
         v1, v2, v3, v4, v6, v7, v8, v9;

  /* initialise array s to zero */

  for (l = 1; l <= 64; ++l) s[l] = 0.0;

  t1b  = 0.0;
  t2b  = 0.0;
  t1d  = 0.0;
  t2d  = 0.0;

  /* set integers m and n */

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  /*  set potential values at 9 nodes  */

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  /* set the inverse matrices ai1 - ai4 */

  set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il);

  set_derivatives_of_z_r_to_u_v(a, -1.0,  1.0);
  set_elements_of_inverse_array(ai1, a);

  set_derivatives_of_z_r_to_u_v(a, -1.0, -1.0);
  set_elements_of_inverse_array(ai2, a);

  set_derivatives_of_z_r_to_u_v(a,  1.0,  1.0);
  set_elements_of_inverse_array(ai3, a);

  set_derivatives_of_z_r_to_u_v(a,  1.0, -1.0);
  set_elements_of_inverse_array(ai4, a);

  /* set the matrix coefficients s and uvv */

  /* set the coefficients on the first and third lines of the matrix */

  if (lo1)
  {

    if (lo2)
    {
      s[1]   = 1.0;
      uvv[1] = 0.5*(v7-v1);
      s[19]  = 1.0;
      uvv[3] = 0.5*(v9-v3);
    }
    else
    {
      s[1]   = 1.0;
      s[5]   = -1.0;
      uvv[1] = -2.0*(v1-v4-v4+v7);
      s[19]  = 1.0;
      s[23]  = -1.0;
      uvv[3] = -2.0*(v3-v6-v6+v9);
    }
  }

  else
  {

    m = k - ip;
    n = m - ip;
    set_mapping_coefficients_for_one_element (amap, bmap, iq, jq-1, il);

    set_derivatives_of_z_r_to_u_v (a,  1.0,  1.0);
    multiply_matrices_a_and_ai (a, ai1, p);

    t1     = -5.5*v1   + 8.0*v4   - 2.5*v7;
    t2     = -2.5*v3   + 8.0*v2   - 5.5*v1;
    t3     = -0.5*v[n] + 4.0*v[m] - 3.5*v[k];

    s[1]   = 3.0*p[1] - p[3] + 4.0*p[13];
    s[2]   = 3.0*p[6] - p[8] - 4.0*p[18];
    s[4]   = p[18];
    s[5]   = -p[13];
    uvv[1] = p[23]*uvc[1] + p[13]*t1 + p[18]*t2 - t3;

    set_derivatives_of_z_r_to_u_v (a,  1.0, -1.0);
    multiply_matrices_a_and_ai (a, ai2, p);

    t1 = -5.5*v3     + 8.0*v6    - 2.5*v9;
    t2 = -5.5*v3     + 8.0*v2    - 2.5*v1;
    t3 = -0.5*v[n+2] + 4.*v[m+2] - 3.5*v[k+2];

    if (lo0)
    {
      pai0   = p[23] / ai2[25];
      s[18]  = -p[18] + pai0*ai2[20];
      s[19]  = 3.0*p[1] - p[3] + 4.0*p[13] + pai0*(ai2[5] -4.0*ai2[15]);
      s[20]  = 3.0*p[6] - p[8] + 4.0*p[18] + pai0*(ai2[10]-4.0*ai2[20]);
      s[23]  = -p[13] + pai0*ai2[15];
      uvv[3] = (p[13]-pai0*ai2[15])*t1 + (p[18]-pai0*ai2[20]) - t3;
      t1b    = t1;
      t2b    = t2;
    }
    else
    {
      s[18]  = -p[18];
      s[19]  = 3.0*p[1] - p[3] + 4.0*p[13];
      s[20]  = 3.0*p[6] - p[8] + 4.0*p[18];
      s[23]  = -p[13];
      uvv[3] = p[23]*uvc[2] + p[13]*t1 + p[18]*t2 - t3;
    }
  }

  /* set coefficients on the fifth and seventh lines of the matrix */

  if (lo2)
  {

    if (lo1)
    {
      s[37]  = 1.0;
      uvv[5] = 0.5*(v7-v1);
      s[55]  = 1.0;
      uvv[7] = 0.5*(v9-v3);
    }
    else
    {
      s[33]  = -1.0;
      s[37]  = 1.0;
      uvv[5] = 2.0*(v1-v4-v4+v7);
      s[51]  = -1.0;
      s[55]  = 1.0;
      uvv[7] = 2.0*(v3-v6-v6+v9);
    }
  }

  else
  {
    l = k + ip + ip;
    m = l + ip;
    n = m + ip;
    set_mapping_coefficients_for_one_element (amap, bmap, iq, jq+1, il);

    set_derivatives_of_z_r_to_u_v (a, -1.0,  1.0);
    multiply_matrices_a_and_ai (a, ai3, p);

    t1     = -2.5*v1   + 8.0*v4   - 5.5*v7;
    t2     = -2.5*v9   + 8.0*v8   - 5.5*v7;
    t3     = -3.5*v[l] + 4.0*v[m] - 0.5*v[n];

    s[33]  = p[13];
    s[37]  = -(3.0*p[1] + p[3] + 4.0*p[13]);
    s[38]  = -(3.0*p[6] + p[8] + 4.0*p[18]);
    s[40]  = p[18];
    uvv[5] = p[23]*uvc[3] + p[13]*t1 + p[18]*t2 - t3;

    set_derivatives_of_z_r_to_u_v (a, -1.0, -1.0);
    multiply_matrices_a_and_ai (a, ai4, p);

    t1 = -2.5*v3     + 8.0*v6     - 5.5*v9;
    t2 = -5.5*v9     + 8.0*v8     - 2.5*v7;
    t3 = -3.5*v[l+2] + 4.0*v[m+2] - 0.5*v[n+2];

    if (lo0)
    {
       pai0   = p[23]/ai4[25];
       s[51]  = p[13]  - pai0*ai4[15];
       s[54]  = -p[18] + pai0*ai4[20];
       s[55]  = -3.*p[1] - p[3] - 4.0*p[13] + pai0*(ai4[5] +4.0*ai4[15]);
       s[56]  = -3.*p[6] - p[8] + 4.0*p[18] + pai0*(ai4[10]-4.0*ai4[20]);
       uvv[7] = (p[13]+pai0*ai4[15])*t1 + (p[18]-pai0*ai4[20])*t2 - t3;
       t1d    = t1;
       t2d    = t2;
    }
    else
    {
      s[51]  = p[13];
      s[54]  = -p[18];
      s[55]  = -(3.0*p[1] + p[3] + 4.0*p[13]);
      s[56]  = -(3.0*p[6] + p[8] - 4.0*p[18]);
      uvv[7] = p[23]*uvc[4] + p[13]*t1 + p[18]*t2 - t3;
    }
  }

  /* set coefficients on the second and sixth lines of the matrix */

  if (lo3)
  {

    if (lo4)
    {
      s[10]  = 1.0;
      uvv[2] = 0.5*(v1-v3);
      s[46]  = 1.0;
      uvv[6] = 0.5*(v7-v9);
    }
    else
    {
      s[10]  = 1.0;
      s[12]  = -1.0;
      uvv[2] = 2.0*(v1-v2-v2+v3);
      s[46]  = 1.0;
      s[48]  = -1.0;
      uvv[6] = 2.0*(v7-v8-v8+v9);
    }
  }

  else
  {
    n = k + ip + ip;
    set_mapping_coefficients_for_one_element (amap, bmap, iq-1, jq, il);

    set_derivatives_of_z_r_to_u_v (a, -1.0, -1.0);
    multiply_matrices_a_and_ai (a, ai1, p);

    t1     = -5.5*v1   + 8.0*v4     - 2.5*v7;
    t2     = -2.5*v3   + 8.0*v2     - 5.5*v1;
    t3     = -3.5*v[k] + 4.0*v[k-1] - 0.5*v[k-2];

    s[9]   = -(3.0*p[2] + p[4] - 4.0*p[14]);
    s[10]  = -(3.0*p[7] + p[9] + 4.0*p[19]);
    s[12]  = p[19];
    s[13]  = -p[14];
    uvv[2] = p[24]*uvc[1] + p[14]*t1 + p[19]*t2 - t3;

    set_derivatives_of_z_r_to_u_v (a,  1.0, -1.0);
    multiply_matrices_a_and_ai (a, ai3, p);

    t1     = -2.5*v1   + 8.0*v4     - 5.5*v7;
    t2     = -2.5*v9   + 8.0*v8     - 5.5*v7;
    t3     = -3.5*v[n] + 4.0*v[n-1] - 0.5*v[n-2];

    s[41]  = p[14];
    s[45]  = -(3.0*p[2] + p[4] + 4.0*p[14]);
    s[46]  = -(3.0*p[7] + p[9] + 4.0*p[19]);
    s[48]  = p[19];
    uvv[6] = p[24]*uvc[3] + p[14]*t1 + p[19]*t2 - t3;
  }

  /* set coefficients on the fourth and eighth lines of the matrix */

  if (lo4)
  {

    if (lo3)
    {
      s[28]  = 1.0;
      uvv[4] = 0.5*(v1-v3);
      s[64]  = 1.0;
      uvv[8] = 0.5*(v7-v9);
    }
    else
    {
      s[26]  = -1.0;
      s[28]  = 1.0;
      uvv[4] = -2.0*(v1-v2-v2+v3);
      s[62]  = -1.0;
      s[64]  = 1.0;
      uvv[8] = -2.0*(v7-v8-v8+v9);
    }
  }

  else
  {

    if (lo0)
    {
      s[26]  = 0.0;
      s[27]  = ai2[2];
      s[28]  = ai2[7];
      s[31]  = 0.0;
      uvv[4] = 0.0;
      s[59]  = 0.0;
      s[62]  = 0.0;
      s[63]  = ai4[2];
      s[64]  = ai4[7];
      uvv[8] = 0.0;
    }
    else
    {
      n = k + ip + ip;
      set_mapping_coefficients_for_one_element(amap, bmap, iq+1, jq, il);

      set_derivatives_of_z_r_to_u_v(a, -1.0, 1.0);
      multiply_matrices_a_and_ai(a, ai2, p);

      t1     = -5.5*v3     + 8.0*v6     - 2.5*v9;
      t2     = -5.5*v3     + 8.0*v2     - 2.5*v1;
      t3     = -0.5*v[k+4] + 4.0*v[k+3] - 3.5*v[k+2];

      s[26]  = -p[19];
      s[27]  = 3.0*p[2] - p[4] + 4.0*p[14];
      s[28]  = 3.0*p[7] - p[9] + 4.0*p[19];
      s[31]  = -p[14];
      uvv[4] = p[24]*uvc[2] + p[14]*t1 + p[19]*t2 - t3;

      set_derivatives_of_z_r_to_u_v (a,  1.0,  1.0);
      multiply_matrices_a_and_ai (a, ai4, p);

      t1     = -2.5*v3     + 8.0*v6     - 5.5*v9;
      t2     = -5.5*v9     + 8.0*v8     - 2.5*v7;
      t3     = -0.5*v[n+4] + 4.0*v[n+3] - 3.5*v[n+2];

      s[59]  = p[14];
      s[62]  = -p[19];
      s[63]  = 3.0*p[2] - p[4] - 4.0*p[14];
      s[64]  = 3.0*p[7] - p[9] + 4.0*p[19];
      uvv[8] = p[24]*uvc[4] + p[14]*t1 + p[19]*t2 - t3;
    }

  }

  /* solve the full matrix equation s * x = uvv by gaussian elimination */

  solve_full_matrix_equation (s, uvv, 8);

  /* if this element is adjacent to axis, reset the cross term derivatives */
  /* uvc[2] and uvc[4]                                                     */

  if (lo0)
  {
     uvc[2] = -(ai2[ 5]*uvv[3] + ai2[10]*uvv[4] + ai2[15]*(t1b-4.0*uvv[3]
            +   uvv[7]) + ai2[20]*(t2b-4.0*uvv[4]+uvv[2])) / ai2[25];
     uvc[4] = -(ai4[ 5]*uvv[7] + ai4[10]*uvv[8] + ai4[15]*(t1d-uvv[3]
            +   4.0*uvv[7]) + ai4[20]*(t2d-4.0*uvv[8]+uvv[6])) / ai4[25];
  }

}


/**********************************************************************/
/**********************************************************************/


/* set_derivatives_of_z_r_to_u_v for setting the derivatives */
/* of z and r to u and v and store them in array a           */


void set_derivatives_of_z_r_to_u_v(double a[], double u, double v)

{
  double zu, zv, zuu, zvv, zuv, ru, rv, ruu, rvv, ruv;

  zu  = map.a1 + map.a3*v + 2.0*map.a4*u + map.a7*v*v
      + 2.0*(map.a6+map.a8*v)*u*v;
  zv  = map.a2 + map.a3*u + 2.0*map.a5*v + map.a6*u*u
      + 2.0*(map.a7+map.a8*u)*u*v;

  ru  = map.b1 + map.b3*v + 2.0*map.b4*u + map.b7*v*v
      + 2.0*(map.b6+map.b8*v)*u*v;
  rv  = map.b2 + map.b3*u + 2.0*map.b5*v + map.b6*u*u
      + 2.0*(map.b7+map.b8*u)*u*v;

  zuu = 2.0*(map.a4 + (map.a6+map.a8*v)*v);
  zvv = 2.0*(map.a5 + (map.a7+map.a8*u)*u);
  zuv = map.a3 + 2.0 * (map.a6*u+map.a7*v+2.0*map.a8*u*v);

  ruu = 2.0*(map.b4 + (map.b6+map.b8*v)*v);
  rvv = 2.0*(map.b5 + (map.b7+map.b8*u)*u);
  ruv = map.b3 + 2.0 * (map.b6*u+map.b7*v+2.0*map.b8*u*v);

  a[ 1] = zu;
  a[ 2] = zv;
  a[ 3] = zuu;
  a[ 4] = zvv;
  a[ 5] = zuv;

  a[ 6] = ru;
  a[ 7] = rv;
  a[ 8] = ruu;
  a[ 9] = rvv;
  a[10] = ruv;

  a[11] = 0.0;
  a[12] = 0.0;
  a[13] = zu*zu;
  a[14] = zv*zv;
  a[15] = zu*zv;

  a[16] = 0.0;
  a[17] = 0.0;
  a[18] = ru*ru;
  a[19] = rv*rv;
  a[20] = ru*rv;

  a[21] = 0.0;
  a[22] = 0.0;
  a[23] = 2.0*zu*ru;
  a[24] = 2.0*zv*rv;
  a[25] = zu*rv + zv*ru;

}


/**********************************************************************/
/**********************************************************************/


/* set_elements_of_inverse_array for setting the elements */
/* for the inverse array                                  */


void set_elements_of_inverse_array(double ai[], double a[])

{
  double c0, c1, c2, c02, uz, vz, ur, vr, uzz, vzz, urr, vrr, uzr, vzr;

  /* compute the derivatives of uz, ur, uzz, urr, uzr, vz, vr, vzz, vrr, vzr */

  c0  = a[1]*a[7] - a[2]*a[6];
  c1  = a[3]*a[7] + a[1]*a[10] - a[5]*a[6] - a[2]*a[8];
  c2  = a[5]*a[7] + a[1]*a[9]  - a[4]*a[6] - a[2]*a[10];
  c02 = c0 * c0;

  uz  =  a[7] / c0;
  vz  = -a[6] / c0;
  ur  = -a[2] / c0;
  vr  =  a[1] / c0;

  uzz =  (a[10]*c0-a[7]*c1)/c02*uz + (a[9] *c0-a[7]*c2)/c02*vz;
  vzz = -(a[8] *c0-a[6]*c1)/c02*uz - (a[10]*c0-a[6]*c2)/c02*vz;
  urr = -(a[5] *c0-a[2]*c1)/c02*ur - (a[4] *c0-a[2]*c2)/c02*vr;
  vrr =  (a[3] *c0-a[1]*c1)/c02*ur + (a[5] *c0-a[1]*c2)/c02*vr;
  uzr =  (a[10]*c0-a[7]*c1)/c02*ur + (a[9] *c0-a[7]*c2)/c02*vr;
  vzr = -(a[8] *c0-a[6]*c1)/c02*ur - (a[10]*c0-a[6]*c2)/c02*vr;

  /* store these value in array ai */

  ai[ 1] = uz;
  ai[ 2] = ur;
  ai[ 3] = uzz;
  ai[ 4] = urr;
  ai[ 5] = uzr;

  ai[ 6] = vz;
  ai[ 7] = vr;
  ai[ 8] = vzz;
  ai[ 9] = vrr;
  ai[10] = vzr;

  ai[11] = 0.0;
  ai[12] = 0.0;
  ai[13] = uz*uz;
  ai[14] = ur*ur;
  ai[15] = uz*ur;

  ai[16] = 0.0;
  ai[17] = 0.0;
  ai[18] = vz*vz;
  ai[19] = vr*vr;
  ai[20] = vz*vr;

  ai[21] = 0.0;
  ai[22] = 0.0;
  ai[23] = 2.0*uz*vz;
  ai[24] = 2.0*ur*vr;
  ai[25] = uz*vr + ur*vz;

}


/**********************************************************************/
/**********************************************************************/


/* multiply_matrices_a_and_ai for multiplying matrix a and matrix ai */
/* and store in array p                                              */


void multiply_matrices_a_and_ai(double a[], double ai[], double p[])

{
  int    i, j, k, l, m, n;
  double sum;

  for (i = 1; i <= 5; ++i)
  {
    for (j = 1; j <= 5; ++j)
    {
      sum = 0.0;
      for (k = 1; k <= 5; ++k)
      {
        l = (k-1)*5 + i;
        m = (j-1)*5 + k;
        sum += a[l] * ai[m];
      }
      n = (j-1)*5+i;
      p[n] = sum;
    }
  }

}


/**********************************************************************/
/**********************************************************************/


/* solve_full_matrix_equation for solving the full matrix equation */
/* using the gaussian elimination and backward substitution method */


void solve_full_matrix_equation(double a[], double b[], int ll)

{
  int    l0, l2, ia, i1, i2, la, lb, lc, ma, i, k, l, n;
  double x, y;

  /* set various constants */

  l0 = ll - 1;
  l2 = ll*ll;

  /* step 1 - gaussian elimination */

  ia = -ll;

  for (l = 1; l <= l0; ++l)
  {
    ia += ll;
    i1 = ia + l;
    i2 = ia + ll;
    x  = a[i1];
    if (x == 0.0) error_message ("diagonal element of matrix is zero ");

    for (i = i1; i <= i2; ++i) a[i] /= x;

    b[l] /= x;
    la   = l + 1;
    ma   = (l-1)*ll;

    for (k = la; k <= ll; ++k)
    {
      ma += ll;
      y  = a[ma+l];
      for ( n = l; n <= ll; ++n) a[n+ma] -= y*a[ia+n];
      b[k] = b[k] - y*b[l];
    }
  }

  /* step 2 - backward substitution */

  b[ll] /= a[l2];
  la = ll;
  for (l = 1; l <= l0; ++l)
  {
    la -= 1;
    lb = la*ll;
    lc = lb - l + 1;
    x  = b[la];
    i  = la;
    for (k = lc; k <= lb; ++k) x -= a[k]*b[++i];

    /* reset appropriate element of b to store the solutions */

    b[la] = x;
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_derivatives_at_middle_nodes for computing the */
/* derivatives at 4 middle nodes of element (iq, jq)     */


void compute_derivatives_at_middle_nodes(double uvm[], double uvv[],
     double uvc[], double v[], double amap[], double bmap[], int k,
     int iq, int jq, int il, int lo0, int lo1, int lo2, int lo3, int lo4)

{
  int    m, n, l, ip;
  double a[26], ai1[26], ai2[26], ai3[26], ai4[26], p[26];
  double v1, v2, v3, v4, v5, v6, v7, v8, v9, a1, b1, c1, a2, b2, c2;
  double vvl, vvr, vuu, vud, t;

  /* set integers m and n */

  ip = il + il + 1;
  m  = k + ip;
  n  = m + ip;

  /* set potential values at 9 nodes */

  v1 = v[k];
  v2 = v[k+1];
  v3 = v[k+2];
  v4 = v[m];
  v5 = v[m+1];
  v6 = v[m+2];
  v7 = v[n];
  v8 = v[n+1];
  v9 = v[n+2];

  /* set the inverse matrices ai1 - ai4 */

  set_mapping_coefficients_for_one_element (amap, bmap, iq, jq, il);

  set_derivatives_of_z_r_to_u_v(a, -1.0,  0.0);
  set_elements_of_inverse_array(ai1, a);

  set_derivatives_of_z_r_to_u_v(a,  0.0,  1.0);
  set_elements_of_inverse_array (ai2, a);

  set_derivatives_of_z_r_to_u_v(a,  1.0,  0.0);
  set_elements_of_inverse_array(ai3, a);

  set_derivatives_of_z_r_to_u_v(a,  0.0, -1.0);
  set_elements_of_inverse_array(ai4, a);

  /* set derivatives at 2 mid-nodes along the left and right edges */

  if (lo1)
  {
    a1 = 1.0;
    b1 = -1.0;
    c1 = -2.0*(v2-v5-v5+v8);
  }
  else
  {
    m = k - ip;
    n = m - ip;
    vvl = 0.75*(v1-v3) - 0.25*(uvv[2]+uvv[4]);

    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq-1, il);

    set_derivatives_of_z_r_to_u_v(a,  1.0,  0.0);
    multiply_matrices_a_and_ai(a, ai1, p);

    a1 = 3.0*p[1] - p[3] + 4.0*p[13];
    b1 = -p[13];
    c1 = (p[8]-3.0*p[6])*vvl - p[13]*(5.5*v2-8.0*v5+2.5*v8)
       + 2.0*p[18]*(v3-v2-v2+v1+0.25*(uvv[4]-uvv[2]))
       + p[23]*uvc[5] + 0.5*v[n+1] - 4.*v[m+1] + 3.5*v[k+1];
  }

  if (lo2)
  {
    a2 = -1.0;
    b2 = 1.0;
    c2 = 2.0*(v2-v5-v5+v8);
  }
  else
  {
    l   = k + ip + ip;
    m   = l + ip;
    n   = m + ip;
    vvr = 0.75*(v7-v9) - 0.25*(uvv[6]+uvv[8]);

    set_mapping_coefficients_for_one_element(amap, bmap, iq, jq+1, il);

    set_derivatives_of_z_r_to_u_v(a, -1.0,  0.0);
    multiply_matrices_a_and_ai(a, ai3, p);

    a2 = p[13];
    b2 = -(3.0*p[1] + p[3] + 4.*p[13]);
    c2 = (p[8]+3.0*p[6])*vvr - p[13]*(2.5*v2-8.0*v5+5.5*v8)
       + 2.0*p[18]*(v9-v8-v8+v7+0.25*(uvv[8]-uvv[6]))
       + p[23]*uvc[7] + 3.5*v[l+1] - 4.0*v[m+1] + 0.5*v[n+1];
  }

  if (lo1 && lo2)
  {
    uvm[1] = 0.5*(v8 - v2);
    uvm[3] = uvm[1];
  }
  else
  {
    t      = a2*b1 - a1*b2;
    uvm[1] =  (c2*b1-c1*b2)/t;
    uvm[3] = -(c2*a1-c1*a2)/t;
  }

  /*  set derivatives at 2 mid-nodes along the upper and lower edges  */

  if (lo3)
  {
    a1 = 1.0;
    b1 = -1.0;
    c1 = 2.0*(v4-v5-v5+v6);
  }
  else
  {
    m = k + ip;
    vuu = 0.75*(v7-v1) - 0.25*(uvv[1]+uvv[5]);

    set_mapping_coefficients_for_one_element(amap, bmap, iq-1, jq, il);
    set_derivatives_of_z_r_to_u_v(a,  0.0, -1.0);
    multiply_matrices_a_and_ai(a, ai2, p);

    a1 = -(3.0*p[7] + p[9] + 4.0*p[19]);
    b1 = p[19];
    c1 = (p[4]+3.*p[2])*vuu
       + 2.0*p[14]*(v1-v4-v4+v7+0.25*(uvv[1]-uvv[5]))
       - p[19]*(2.5*v6-8.*v5+5.5*v4)
       + p[24]*uvc[6] + 3.5*v[m] - 4.*v[m-1] + 0.5*v[m-2];
  }

  if (lo4)
  {
    a2 = -1.0;
    b2 = 1.0;
    c2 = -2.0*(v4-v5-v5+v6);
  }
  else
  {
    m = k + ip;
    if (lo0)
    {
      a2 = 0.0;
      b2 = ai4[7];
      c2 = -ai4[2]*(-0.75*v3+0.75*v9-0.25*uvv[3]-0.25*uvv[7]);
    }
    else
    {
      vud = 0.75*(v9-v3) - 0.25*(uvv[3]+uvv[7]);

      set_mapping_coefficients_for_one_element(amap, bmap, iq+1, jq, il);

      set_derivatives_of_z_r_to_u_v(a,  0.0,  1.0);
      multiply_matrices_a_and_ai(a, ai4, p);

      a2 = -p[19];
      b2 = 3.0*p[7] - p[9] + 4.0*p[19];
      c2 = (p[4]-3.0*p[2])*vud
         + 2.0*p[14]*(v3-v6-v6+v9+0.25*(uvv[3]-uvv[7]))
         - p[19]*(5.5*v6-8.*v5+2.5*v4)
         + p[24]*uvc[8] + 3.5*v[m+2] - 4.0*v[m+3] + 0.5*v[m+4];
    }
  }

  if (lo3 && lo4)
  {
    uvm[2] = 0.5*(v4 - v6);
    uvm[4] = uvm[2];
  }
  else
  {
    t = a2*b1 - a1*b2;
    uvm[2] =  (c2*b1-c1*b2) / t;
    uvm[4] = -(c2*a1-c1*a2) / t;
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_potential_and_field for computing the accelerating terms */
/* from the potentials and derivatives at vertices of element        */


void compute_potential_and_field(double *vi, double *ez, double *er,
     double *ezz, double *err, double *ezr, double v[], double amap[],
     double bmap[], double duv[], double uq, double vq, double coef,
     int iq, int jq, int il)

{
  int    ii, jj, ip, k, k1, k2, l;
  double ceta, vux, vvx, vuux, vvvx, vuvx;
  double vx[26], a[26], ai[26], anu[6], anv[6], anu1[6], anv1[6],
     anu2[6], anv2[6];

  /* set some variables */

  ceta = coef*param.eta;

  ii = iq + iq - 1;
  jj = jq + jq - 2;
  ip = il + il + 1;
  k  = jj*ip + ii;
  k1 = k + ip;
  k2 = k1 + ip;
  l  = 16*((jq-1)*il + iq - 1);

  /* set array vx with approriate potentials and derivatives in one element */

  vx[1]  = v[k+2];
  vx[2]  = v[k+1];
  vx[3]  = v[k];
  vx[4]  = duv[l+4];
  vx[5]  = duv[l+2];

  vx[6]  = v[k1+2];
  vx[7]  = v[k1+1];
  vx[8]  = v[k1];
  vx[9]  = duv[l+12];
  vx[10] = duv[l+10];

  vx[11] = v[k2+2];
  vx[12] = v[k2+1];
  vx[13] = v[k2];
  vx[14] = duv[l+8];
  vx[15] = duv[l+6];

  vx[16] = duv[l+3];
  vx[17] = duv[l+9];
  vx[18] = duv[l+1];
  vx[19] = duv[l+14];
  vx[20] = duv[l+13];

  vx[21] = duv[l+7];
  vx[22] = duv[l+11];
  vx[23] = duv[l+5];
  vx[24] = duv[l+16];
  vx[25] = duv[l+15];

  /* for electrostatic field if jq == 1, set vx[4] = vx[5] = 0 */

  if (coef == 1.0 && jq == 1)
  {
    vx[4] = 0.0;
    vx[5] = 0.0;
  }

  /* set anu and anv for the shape functions */

  set_shape_function_and_derivatives (anu, anu1, anu2, uq);
  set_shape_function_and_derivatives (anv, anv1, anv2, vq);

  /* compute potential and derivatives vi, vux, vvx, vuux, vvvx and vuvx */
  /* from the shape functions                                            */

  *vi  = compute_potential_derivatives(anu,   anv, vx);
  vux  = compute_potential_derivatives(anu1,  anv, vx);
  vvx  = compute_potential_derivatives(anu,  anv1, vx);
  vuux = compute_potential_derivatives(anu2,  anv, vx);
  vvvx = compute_potential_derivatives(anu,  anv2, vx);
  vuvx = compute_potential_derivatives(anu1, anv1, vx);

  /* compute the actual field components ez, er, ezz, err and ezr */

  set_mapping_coefficients_for_one_element(amap, bmap, iq, jq, il);
  set_derivatives_of_z_r_to_u_v(a, uq, vq);
  set_elements_of_inverse_array(ai, a);

  *ez  = ceta*(vux*ai[1]+vvx*ai[6]);
  *er  = ceta*(vux*ai[2]+vvx*ai[7]);
  *ezz = ceta*(vux*ai[ 3]+vvx*ai[ 8]+vuux*ai[13]+vvvx*ai[18]+vuvx*ai[23]);
  *err = ceta*(vux*ai[ 4]+vvx*ai[ 9]+vuux*ai[14]+vvvx*ai[19]+vuvx*ai[24]);
  *ezr = ceta*(vux*ai[ 5]+vvx*ai[10]+vuux*ai[15]+vvvx*ai[20]+vuvx*ai[25]);

}


/**********************************************************************/
/**********************************************************************/


/* set_shape_function_and_derivatives for setting the shape function */
/* and the first and second derivatives                              */


void set_shape_function_and_derivatives(double an[], double an1[],
     double an2[], double x)

{

  double x2, x3, x4;

  x2 = x*x;
  x3 = x2*x;
  x4 = x2*x2;

  an[1]  =       -0.75*x +     x2 + 0.25*x3 - 0.5*x4;
  an[2]  =  1.0          - 2.0*x2           +     x4;
  an[3]  =        0.75*x +     x2 - 0.25*x3 - 0.5*x4;
  an[4]  = -0.25*(x-x2-x3+x4);
  an[5]  = -0.25*(x+x2-x3-x4);

  an1[1] = -0.75 + 2.0*x + 0.75*x2 - 2.0*x3;
  an1[2] = -4.0*(x-x3);
  an1[3] =  0.75 + 2.0*x - 0.75*x2 - 2.0*x3;
  an1[4] = -0.25*(1.0-2.0*x-3.0*x2+4.0*x3);
  an1[5] = -0.25*(1.0+2.0*x-3.0*x2-4.0*x3);

  an2[1] =  2.0 + 1.5*x - 6.0*x2;
  an2[2] = -4.0*( 1.0 - 3.0*x2);
  an2[3] =  2.0 - 1.5*x - 6.0*x2;
  an2[4] = -0.5*(-1.0-3.0*x+6.0*x2);
  an2[5] = -0.5*( 1.0-3.0*x-6.0*x2);

}


/**********************************************************************/
/**********************************************************************/


/* compute_potential_derivatives for setting potential or derivatives */
/* from the shape functions                                           */


double compute_potential_derivatives(double au[], double av[], double vx[])

{
  double sum;
  int    i, j, k;

  sum = 0.0;
  k   = 0;

  for (i = 1; i <= 5; ++i)
  for (j = 1; j <= 5; ++j)
  sum += au[i]*av[j]*vx[++k];

  return sum;

}


/**********************************************************************/
/**********************************************************************/


void compute_one_trajectory_by_rk_method(double veli, int n)

{
  double zp, xp, yp, zdotp, xdotp, ydotp, zp1;
  double t, tm, tf, veq2, aeq, ds;
  double cdz1, cdx1, cdy1, cz1, cx1, cy1;
  double cdz2, cdx2, cdy2, cz2, cx2, cy2;
  double cdz3, cdx3, cdy3, cz3, cx3, cy3;
  double cdz4, cdx4, cdy4, cz4, cx4, cy4;
  double *zrx, *zrx2;
  double zqp, dz, vx, vy, vz, vdot2;
  int    iexit, iflag = 1;
  int    i, istep = 4;

  /* allocate array zrx for storing z and r coordinates */

  zrx = new_double_vector (0, 2*iflag*ray.nstep+2);

  /* record the starting point on the cathode */

  ++istep;
  zrx[istep] = ray.zqi[n];
  ++istep;
  zrx[istep] = ray.xqi[n];

  /* compute trajectory using Runge-Kutta method */
  do
  {

    /* set coordinates and velocity componenets for starting point */

    zp     = ray.zq;
    xp     = ray.xq;
    yp     = ray.yq;
    ray.rp = ray.rq;
    zdotp  = ray.zdotq;
    xdotp  = ray.xdotq;
    ydotp  = ray.ydotq;

    /* compute field components */

    compute_electrostatic_and_magnetic_fields(veli);

    if (ray.ihit) break;
    if (ele.iele == 0 && mag.imag == 0)  break;

    /* set time step t */

    iexit = 0;

    veq2 = ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq;
    t    = ray.t0;

    if (ele.iele == 1)
    {
      aeq  = sqrt(ele.ez*ele.ez + ele.er*ele.er);
      ds   = ele.sl*param.dt;
      if (aeq*ds > 1.e-5*veq2)  t = (-sqrt(veq2)+sqrt(veq2+2.0*aeq*ds))/aeq;
      else if (veq2 > 0.0)  t = ds/sqrt(veq2);
      ray.t0 = t;
    }

    if (mag.imag == 1)
    {
      ds = mag.sl*param.dt;
      tm = t;
      if (veq2 > 0.0)  tm = ds/sqrt(veq2);
      if (ele.iele != 1 || (ele.iele && tm < t))  t = tm;
    }

    /* compute field components - 1 */

    start:
    if (iexit != 0)
    {
      ray.zq    = zp;
      ray.rq    = ray.rp;
      ray.xq    = xp;
      ray.yq    = yp;
      ray.zdotq = zdotp;
      ray.xdotq = xdotp;
      ray.ydotq = ydotp;

      compute_electrostatic_and_magnetic_fields(veli);
      if (ele.iele == 0 && mag.imag == 0)  break;
    }

    /* calculate Runge-Kutta coefficients - 1 */

    set_acceleration_components();
    cdz1 = ray.z2*t;
    cdx1 = ray.x2*t;
    cdy1 = ray.y2*t;
    cz1  = zdotp *t;
    cx1  = xdotp *t;
    cy1  = ydotp *t;

    /* compute field components - 2 */

    zp1 = zp + 0.5*cz1;
    if (zp1 > ray.zexit)
    {
      iexit = 1;
      t *= (ray.zexit - zp)/(zp1-zp);
      goto start;
    }
    ray.zq    = zp1;
    ray.xq    = xp + 0.5*cx1;
    ray.yq    = yp + 0.5*cy1;
    ray.rq    = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
    ray.zdotq = zdotp + 0.5*cdz1;
    ray.xdotq = xdotp + 0.5*cdx1;
    ray.ydotq = ydotp + 0.5*cdy1;
    compute_electrostatic_and_magnetic_fields(veli);
    if (ele.iele == 0 && mag.imag == 0)  break;

    /* calculate Runge-Kutta coefficients - 2 */

    set_acceleration_components();
    cdz2 = ray.z2*t;
    cdx2 = ray.x2*t;
    cdy2 = ray.y2*t;
    cz2  = (zdotp+0.5*cdz1)*t;
    cx2  = (xdotp+0.5*cdx1)*t;
    cy2  = (ydotp+0.5*cdy1)*t;

    /* compute field components - 3 */

    zp1 = zp + 0.5*cz2;
    if (zp1 > ray.zexit)
    {
      iexit = 1;
      t *= (ray.zexit - zp)/(zp1-zp);
      goto start;
    }
    ray.zq    = zp1;
    ray.xq    = xp + 0.5*cx2;
    ray.yq    = yp + 0.5*cy2;
    ray.rq    = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
    ray.zdotq = zdotp + 0.5*cdz2;
    ray.xdotq = xdotp + 0.5*cdx2;
    ray.ydotq = ydotp + 0.5*cdy2;
    compute_electrostatic_and_magnetic_fields(veli);
    if (ele.iele == 0 && mag.imag == 0)  break;

    /* calculate Runge-Kutta coefficients - 3 */

    set_acceleration_components();
    cdz3 = ray.z2*t;
    cdx3 = ray.x2*t;
    cdy3 = ray.y2*t;
    cz3  = (zdotp+0.5*cdz2)*t;
    cx3  = (xdotp+0.5*cdx2)*t;
    cy3  = (ydotp+0.5*cdy2)*t;

    /* compute field components - 4 */

    zp1 = zp + cz3;
    if (zp1 > ray.zexit)
    {
      iexit = 1;
      t *= (ray.zexit - zp)/(zp1-zp);
      goto start;
    }
    ray.zq    = zp1;
    ray.xq    = xp + cx3;
    ray.yq    = yp + cy3;
    ray.rq    = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
    ray.zdotq = zdotp + cdz3;
    ray.xdotq = xdotp + cdx3;
    ray.ydotq = ydotp + cdy3;
    compute_electrostatic_and_magnetic_fields(veli);
    if (ele.iele == 0 && mag.imag == 0)  break;

    /* calculate Runge-Kutta coefficients - 4 */

    set_acceleration_components();
    cdz4 = ray.z2*t;
    cdx4 = ray.x2*t;
    cdy4 = ray.y2*t;
    cz4  = (zdotp+cdz3)*t;
    cx4  = (xdotp+cdx3)*t;
    cy4  = (ydotp+cdy3)*t;

    /* compute new values of coordinates and velocity components */

    zp1 = zp + (cz1+cz2+cz2+cz3+cz3+cz4)/6.0;
    if (zp1 < ray.zexit) tf = 1.0;
    else  tf = (ray.zexit-zp)/(zp1-zp);

    ray.zq    = zp + tf*(cz1+cz2+cz2+cz3+cz3+cz4)/6.0;
    ray.xq    = xp + tf*(cx1+cx2+cx2+cx3+cx3+cx4)/6.0;
    ray.yq    = yp + tf*(cy1+cy2+cy2+cy3+cy3+cy4)/6.0;
    ray.zdotq = zdotp + tf*(cdz1+cdz2+cdz2+cdz3+cdz3+cdz4)/6.0;
    ray.xdotq = xdotp + tf*(cdx1+cdx2+cdx2+cdx3+cdx3+cdx4)/6.0;
    ray.ydotq = ydotp + tf*(cdy1+cdy2+cdy2+cdy3+cdy3+cdy4)/6.0;

    ray.rq    = sqrt(ray.xq*ray.xq+ray.yq*ray.yq);
    ray.thq   = arctan2(ray.yq, ray.xq);

    /* record the energy at output energy plane zenergy */

    if (ray.ienergy)
    {
      if (zp <= ray.zenergy && ray.zq >= ray.zenergy)
      {
        zqp = ray.zq - zp;
        if (zqp > 0.0)
        {
          dz = (ray.zenergy-zp)/zqp;
          vx = xdotp + (ray.xdotq-xdotp)*dz;
          vy = ydotp + (ray.ydotq-ydotp)*dz;
          vz = zdotp + (ray.zdotq-zdotp)*dz;

          ray.xet[n]     = xp + (ray.xq-xp)*dz;
          ray.yet[n]     = yp + (ray.yq-yp)*dz;
          ray.xef[n]     = vx;
          ray.yef[n]     = vy;
          ray.zef[n]     = vz;
          vdot2          = vx*vx+vy*vy+vz*vz;
          ray.energyt[n] = (param.eps0 == 0.0) ? vdot2/(2.*param.eta)
                         : (-1.0+sqrt(1.+2.*vdot2*param.eps0/param.eta))/(2.*param.eps0);
        }
        else
        {
          ray.xet[n]     = xp;
          ray.yet[n]     = yp;
          ray.xef[n]     = xdotp;
          ray.yef[n]     = ydotp;
          ray.zef[n]     = zdotp;
          vdot2          = xdotp*xdotp+ydotp*ydotp+zdotp*zdotp;
          ray.energyt[n] = (param.eps0 == 0.0) ? vdot2/(2.*param.eta)
                         : (-1.0+sqrt(1.+2.*vdot2*param.eps0/param.eta))/(2.*param.eps0);
        }
      }
    }

    /* record the z and r coordinates on zrx */

    ++istep;
    if (istep > 2*iflag*ray.nstep)
    {
      ++iflag;
      if (iflag == 2*(iflag/2))
      {
        zrx2 = new_double_vector (0, 2*iflag*ray.nstep+2);
        for (i = 1; i <= 2*(iflag-1)*ray.nstep; ++i)  zrx2[i] = zrx[i];
      }
      else
      {
        zrx = new_double_vector (0, 2*iflag*ray.nstep+2);
        for (i = 1; i <= 2*(iflag-1)*ray.nstep; ++i)  zrx[i] = zrx2[i];
      }
    }

    if (iflag != 2*(iflag/2))
    {
      zrx[istep] = ray.zq;
      ++istep;
      zrx[istep] = ray.rq;
    }
    else
    {
      zrx2[istep] = ray.zq;
      ++istep;
      zrx2[istep] = ray.rq;
    }
  }
  while (iexit == 0);

  /* if iexit = 1, set the final coordinates on zrx */

  if (iexit == 1)
  {
    ++istep;
    if (iflag != 2*(iflag/2))
    {
      zrx[istep] = ray.zq;
      ++istep;
      zrx[istep] = sqrt(ray.xq*ray.xq+ray.yq*ray.yq);
    }
    else
    {
      zrx2[istep] = ray.zq;
      ++istep;
      zrx2[istep] = sqrt(ray.xq*ray.xq+ray.yq*ray.yq);
    }
  }

  /* set the initial coordinates on zrx */

  if (iflag != 2*(iflag/2))
  {
    zrx[1] = (double)istep;
    zrx[2] = 0.0;
    zrx[3] = ray.zrint[1];
    zrx[4] = ray.zrint[2];
  }
  else
  {
    zrx2[1] = (double)istep;
    zrx2[2] = 0.0;
    zrx2[3] = ray.zrint[1];
    zrx2[4] = ray.zrint[2];
  }

  /* write z and r coordinates for each trajectory on direct access file */

  ++ray.itstep;

  if (iflag != 2*(iflag/2))
    direct_access_write (ray_file, ray.itstep, ray.recl, zrx, 1, istep);
  else
    direct_access_write (ray_file, ray.itstep, ray.recl, zrx2, 1, istep);

  ray.itstep += istep/2 - 1;

  /* store the compute trajectories in arrays xqf, yqf, xdf, ydf and zdf */

  ray.xqf[n] = ray.xq;
  ray.yqf[n] = ray.yq;
  ray.zqf[n] = (iexit == 0)  ? ray.zq : ray.zexit;
  ray.xdf[n] = ray.xdotq;
  ray.ydf[n] = ray.ydotq;
  ray.zdf[n] = ray.zdotq;

  delete_double_vector (zrx, 0);
  if (iflag > 1)  delete_double_vector (zrx2, 0);

}


/**********************************************************************/
/**********************************************************************/


/* compute_electrostatic_and_magnetic_fields for computing            */
/* both electrostatic and magnetic field components at point (zq, rq) */


void compute_electrostatic_and_magnetic_fields(double veli)

{
  int ihite = 0, ihitm = 0;

  compute_electrostatic_field_components(veli, &ihite);

  if ( param.m == 1) compute_magnetic_field_components(&ihitm);

  ray.ihit = (ihite || ihitm) ? 1 : 0;

}


/**********************************************************************/
/**********************************************************************/


/* compute_electrostatic_field_components for computing electrostatic */
/* field components at point (zq, rq)                                 */


void compute_electrostatic_field_components(double veli, int *ihite)

{
  int    ichecke, imeshe;
  int    nm = 0, i1, i2, j1, j2, i, j, k;
  double veng1, veng2;

  /* check if point (zq, rq) is inside electrostatic source mesh */

  ichecke = check_point_inside_mesh(ele.z, ele.r, ele.ip, ele.jp);

  if (ichecke != 1)  /* point is outside source region */
  {
    ele.ez   = 0.0;
    ele.er   = 0.0;
    ele.ezz  = 0.0;
    ele.err  = 0.0;
    ele.ezr  = 0.0;
    ele.iele = 0;
  }
  else  /* point is inside source region */
  {
    do
    {
      ele.iele = 1;
      imeshe = compute_field_components
               (ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                &ele.sl, &ele.uq, &ele.vq, ele.iq, ele.jq, ele.il, 1.0);

      /* if point is inside mesh element (iq, jq),            */
      /* check if trajectory hits the electrode               */
      /* check if potential is positive                       */
      /* store the intersection point at the mid-plane of element */

      if (imeshe)
      {

        if (ele.iflag[(ele.jq-1)*ele.il+ele.iq] >= 10)
        {
          *ihite = 1;
          break;
        }

        if (ele.vi+veli <= 0.0)
        {
          *ihite = 1;
          break;
        }

        /* if ele.jq = 1, adjust velocity components according to potential */

        if (param.el == 0 && ele.jq == 1)
        {
          veng1 = 2.0*param.eta*(ele.vi+veli);
          veng2 = ray.zdotq*ray.zdotq + ray.xdotq*ray.xdotq + ray.ydotq*ray.ydotq;
          if (veng2 > 0.0)
          {
            ray.zdotq *= sqrt(veng1/veng2);
            ray.xdotq *= sqrt(veng1/veng2);
            ray.ydotq *= sqrt(veng1/veng2);
          }
        }
        break;
      }

      /* if point is not inside mesh element (iq, jq),      */
      /* search the surrounding elements and find a new one */

      else
      {
        if (ele.uq >  1.0001)
        {
          ++ele.jq;
          if (ele.jq > ele.jl)
          {
            ele.iele  = 0;
            ele.jq    = ele.jl;
            break;
          }
        }
        else if (ele.uq < -1.0001)
        {
          --ele.jq;
          if (ele.jq < 1)
          {
            *ihite    = 1;
            ele.jq    = 1;
            break;
          }
        }
        else if (ele.vq >  1.0001)
        {
          --ele.iq;
          if (ele.iq < 1)
          {
            ele.iele  = 0;
            ele.iq    = 1;
            break;
          }
        }
        else if (ele.vq < -1.0001 && ele.iq < ele.il) ++ele.iq;


        /* if the element cannot be found, search the surrounding elements */

        if (++nm > ele.il+ele.jl)
        {
          i1 = (ele.iq > 2)         ? ele.iq-2 : 1;
          i2 = (ele.iq < ele.il-1)  ? ele.iq+2 : ele.il;
          j1 = (ele.jq > 2)         ? ele.jq-2 : 1;
          j2 = (ele.jq < ele.jl-1)  ? ele.jq+2 : ele.jl;
          for (i = i1; i <= i2; ++i)
          for (j = j1; j <= j2; ++j)
          {
            k = compute_field_components
               (ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);
            if (k)
            {
              ele.iq = i;
              ele.jq = j;
              goto label1;
            }
          }

          /* again if the element cannot be found, search the whole area */

          for (i = 1; i <= ele.il; ++i)
          for (j = 1; j <= ele.jl; ++j)
          {
            k = compute_field_components
               (ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);
            if (k)
            {
              ele.iq = i;
              ele.jq = j;
              goto label1;
            }
          }
          error_message ("The Source-element where the ray lies not found");

          label1: break;
        }

      }

    }
    while (1);
  }

}


/**********************************************************************/
/**********************************************************************/


/* check_point_inside_mesh for checking if point(ray.zq, ray.rq) is */
/* inside the electrostatic source or magentic lens mesh            */

int check_point_inside_mesh(double z[], double r[], int ip, int jp)

{
  int    icheck, inl = 0, inr = 0, ino = 0;
  int    i, ipjp, ijp1;
  double z1, r1, z2, r2;

  /* set some integers */

  ipjp  = ip*jp;
  ijp1  = ipjp - ip + 1;

  /* check if point is inside the left-hand boundary */

  for (i = 1; i< ip; ++i)
  {
    z1 = z[i];
    r1 = r[i];
    z2 = z[i+1];
    r2 = r[i+1];
    if ((r2-fabs(ray.rq))*(z1-ray.zq)-(r1-fabs(ray.rq))*(z2-ray.zq) >= 0.0)
    {
      inl = 1;
      break;
    }
  }

  /* check if point is inside the right-hand boundary */

  if (inl)
  for (i = ijp1; i < ipjp; ++i)
  {
    z1 = z[i];
    r1 = r[i];
    z2 = z[i+1];
    r2 = r[i+1];
    if ((r2-fabs(ray.rq))*(z1-ray.zq)-(r1-fabs(ray.rq))*(z2-ray.zq) < -1.e-8*fabs(r1-r2))
    {
      inr = 1;
      break;
    }
  }

  /* check if point is inside the outer boundary */

  if (inl && inr)
  for (i = 1; i < ijp1; i += ip)
  {
    z1 = z[i];
    r1 = r[i];
    z2 = z[i+ip];
    r2 = r[i+ip];
    if ((r2-fabs(ray.rq))*(z1-ray.zq)-(r1-fabs(ray.rq))*(z2-ray.zq) <= 0.0)
    {
      ino = 1;
      break;
    }
  }

  icheck = inl * inr * ino;
  return icheck;

}


/**********************************************************************/
/**********************************************************************/


void compute_magnetic_field_components(int *ihitm)

{
  int    icheckm, imeshm;
  int    nm = 0, i1, i2, j1, j2, i, j, k;
  double dz, bax, bax1, bax2, bax3, r2;

  /* compute magnetic flux density from the axial fields */

  if (mag.iaxb)
  {
    /* search mesh point j, which makes zq between mag.z[j] and mag.z[j+1] */

    for (j = 1; j < ele.jp; ++j)
      if (ray.zq >= mag.zax[j] && ray.zq <= mag.zax[j+1]) break;

    /* set the axial flux density and its derivatives at zq */

    dz   = (ray.zq - mag.zax[j])/(mag.zax[j+1] - mag.zax[j]);
    bax  = mag.b[j]  + (mag.b[j+1]-mag.b[j])*dz;
    bax1 = mag.b1[j] + (mag.b1[j+1]-mag.b1[j])*dz;
    bax2 = mag.b2[j] + (mag.b2[j+1]-mag.b2[j])*dz;
    bax3 = mag.b3[j] + (mag.b3[j+1]-mag.b3[j])*dz;

    /* compute magnetic field components */

    r2      = ray.rq * ray.rq;
    mag.ez  = param.eta*(bax - 0.25*bax2*r2);
    mag.er  = param.eta*(-0.5*bax1 + 0.0625*bax3*r2)*ray.rq;
    mag.ezz = param.eta*(bax1 - 0.25*bax3*r2*ray.rq);
    mag.err = param.eta*(-0.5*bax1 + 3.0*bax3*r2/16.0);
    mag.ezr = -param.eta*0.5*bax2*ray.rq;
  }

  /* compute magnetic flux density from the magnetic potentials in space */

  else
  {
    /* check if point (zq, rq) is inside magnetic lens mesh */

    icheckm = check_point_inside_mesh(mag.z, mag.r, mag.ip, mag.jp);

    if (icheckm != 1)  /* point is outside magnetic lens region */
    {
      mag.ez   = 0.0;
      mag.er   = 0.0;
      mag.ezz  = 0.0;
      mag.err  = 0.0;
      mag.ezr  = 0.0;
      mag.imag = (ray.zq < mag.z[1] && fabs(ray.rq) < mag.r[1]) ? -1 : 0;
    }
    else  /* point is inside magnetic lens region */
    {
      do
      {
        mag.imag = 1;
        imeshm = compute_field_components
                 (mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                  &mag.sl, &mag.uq, &mag.vq, mag.iq, mag.jq, mag.il, constant.mu0);

        /* if point is inside mesh element (iq, jq),            */
        /* check if trajectory hits the pole piece              */

        if (imeshm)
        {
          if (mag.iflag[(mag.jq-1)*mag.il+mag.iq] >= 10)  *ihitm = 1;
          break;
        }

        /* if point is not inside mesh element (iq, jq),      */
        /* search the surrounding elements and find a new one */

        else
        {
          if (mag.uq >  1.0001)
          {
            ++mag.jq;
            if (mag.jq > mag.jl)
            {
              mag.imag  = 0;
              break;
            }
          }
          else if (mag.uq < -1.0001)
          {
            --mag.jq;
            if (mag.jq < 1)
            {
              mag.imag = -1;
              break;
            }
          }
          else if (mag.vq >  1.0001)
          {
            --mag.iq;
            if (mag.iq < 1)
            {
              mag.imag  = 0;
              break;
            }
          }
          else if (mag.vq < -1.0001 && mag.iq < mag.il) ++mag.iq;


          /* if the element cannot be found, search the surrounding elements */

          if (++nm > mag.il+mag.jl)
          {
            i1 = (mag.iq > 2)         ? mag.iq-2 : 1;
            i2 = (mag.iq < mag.il-1)  ? mag.iq+2 : mag.il;
            j1 = (mag.jq > 2)         ? mag.jq-2 : 1;
            j2 = (mag.jq < mag.jl-1)  ? mag.jq+2 : mag.jl;
            for (i = i1; i <= i2; ++i)
            for (j = j1; j <= j2; ++j)
            {
              k = compute_field_components
                 (mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                  &mag.sl, &mag.uq, &mag.vq, i, j, mag.il, constant.mu0);
              if (k)
              {
                mag.iq = i;
                mag.jq = j;
                goto label1;
              }
            }

            /* again if the element cannot be found, search the whole area */

            for (i = 1; i <= mag.il; ++i)
            for (j = 1; j <= mag.jl; ++j)
            {
              k = compute_field_components
                 (mag.v, mag.duv, mag.amap, mag.bmap, mag.iflag, mag.fflag,
                  &mag.sl, &mag.uq, &mag.vq, i, j, mag.il, constant.mu0);
              if (k)
              {
                mag.iq = i;
                mag.jq = j;
                goto label1;
              }
            }
            error_message ("The mag-element where the ray lies not found");

            label1: break;
          }
        }

      }
      while (1);
    }
  }

}


/**********************************************************************/
/**********************************************************************/


void set_acceleration_components(void)

{
  double cthq, sthq, cthq2, sthq2, ex, ey, exx, eyy, exy, exz, eyz,
         ext, eyt, ezt;

  /* set sine and cosine values of ray.thq */

  cthq  = cos(ray.thq);
  sthq  = sin(ray.thq);
  cthq2 = cthq*cthq;
  sthq2 = sthq*sthq;

  /* if it is in the magnetic lens region (i.e. mag.imag == 1), */
  /* set accelerating terms for magnetic fields                 */

  if (mag.imag == 1 || mag.iaxb)
  {
    ex  = mag.er*cthq;
    ey  = mag.er*sthq;

    exx = mag.err*cthq2;
    eyy = mag.err*sthq2;

    exy = mag.err*sthq*cthq;
    exz = mag.ezr*cthq;
    eyz = mag.ezr*sthq;

    ray.x2  =     ey*ray.zdotq - mag.ez*ray.ydotq;
    ray.y2  = mag.ez*ray.xdotq -     ex*ray.zdotq;
    ray.z2  =     ex*ray.ydotq -     ey*ray.xdotq;

    ext = exx*ray.xdotq + exy*ray.ydotq +     exz*ray.zdotq;
    eyt = exy*ray.xdotq + eyy*ray.ydotq +     eyz*ray.zdotq;
    ezt = exz*ray.xdotq + eyz*ray.ydotq + mag.ezz*ray.zdotq;

    ray.x3  =     ey*ray.z2 + eyt*ray.zdotq - mag.ez*ray.y2 - ezt*ray.ydotq;
    ray.y3  = mag.ez*ray.x2 + ezt*ray.xdotq -     ex*ray.z2 - ext*ray.zdotq;
    ray.z3  =     ex*ray.y2 + ext*ray.ydotq -     ey*ray.x2 - eyt*ray.xdotq;
  }
  else
  {
    ray.x2 = 0.0;
    ray.y2 = 0.0;
    ray.z2 = 0.0;

    ray.x3 = 0.0;
    ray.y3 = 0.0;
    ray.z3 = 0.0;
  }

  /* if it is in the electrostatic source region (i.e. ele.iele == 1), */
  /* set accelerating terms for electrostatic fields                   */

  if (ele.iele == 1)
  {
    ex  = ele.er*cthq;
    ey  = ele.er*sthq;

    exx = ele.err*cthq2;
    eyy = ele.err*sthq2;

    exy = ele.err*sthq*cthq;
    exz = ele.ezr*cthq;
    eyz = ele.ezr*sthq;

    ray.x2 += ex;
    ray.y2 += ey;
    ray.z2 += ele.ez;

    ray.x3 += exx*ray.xdotq + exy*ray.ydotq + exz*ray.zdotq;
    ray.y3 += exy*ray.xdotq + eyy*ray.ydotq + eyz*ray.zdotq;
    ray.z3 += exz*ray.xdotq + eyz*ray.ydotq + ele.ezz*ray.zdotq;
  }

}


/*********************************************************************/
/*********************************************************************/


/*  direct_access_write for writing unformatted data to a file  */
/*                      in random access mode                   */

/*  fp    = file pointer            */
/*  recno = record number           */
/*  recl  = record length in bytes  */
/*  a[]   = double precision array  */
/*  is    = starting index of a[]   */
/*  ie    = ending index   of a[]   */


void direct_access_write(FILE *fp, int recno, int recl, double a[],
     int is, int ie)

{
  int ier;
  int offset;

  offset = (recno-1)*recl;

  ier = fseek (fp, offset, SEEK_SET );
  if (ier==-1)
  {
    printf("recl    %5ld \n",   recl);
    printf("recno   %5ld \n",  recno);
    printf("offset  %5ld \n", offset);
    error_message("in fseek in direct access write");
  }

  ier = fwrite ((void*)&a[is], sizeof(double), (int)(ie-is+1), fp);
  if (ier==-1) error_message("in write in direct access write");

}


/**********************************************************************/
/**********************************************************************/


/* write_out_computed_trajectories for writing out the computed */
/* trajectories at exit plane                                   */

void write_out_computed_trajectories(void)

{
  int    n;
  double zq, xq, yq, xp, yp, dv;

  /* write title and headings on res_file */

  fputs (title.titlee, res_file);
  if (param.m == 1)
    fputs (title.titlem, res_file);
  else
    fprintf (res_file, "\n");
  fprintf (res_file, " \n");

  if (param.units == 'm')
    fprintf(res_file,"Exit Plane                (mm) = %15.6lg\n\n",
            1.e3*ray.zexit);
  else
    fprintf(res_file,"Exit Plane                (um) = %15.6lg\n\n",
            1.e6*ray.zexit);

  fprintf(res_file,"Beam Energy at Exit Plane (eV) = %15.6lf\n\n",
    ele.v[ele.ip*ele.jp]-ele.vcat);

  fprintf(res_file,"Time Step Factor               = %15.6lf\n\n",
    param.dt);

  /* write out initial trajectories */

  fprintf (res_file, "\nInitial Trajectory Data :\n\n");

  if (param.units == 'm')
    fprintf (res_file,
    "\ndE (eV)     Zinit (mm)     Xinit (mm)     Yinit (mm)    Xslope_init    Yslope_init\n\n");
  else
    fprintf (res_file,
    "\ndE (eV)     Zinit (mm)     Xinit (um)     Yinit (um)    Xslope_init    Yslope_init\n\n");

  for (n = 1; n <= ray.nti; ++n)
  {
    dv = ray.dv[n];
    zq = ray.zqi[n];
    xq = ray.xqi[n];
    yq = ray.yqi[n];
    if (ray.zdi[n] == 0.0 )  xp = yp = 0.0;
    else
    {
      xp = ray.xdi[n]/ray.zdi[n];
      yp = ray.ydi[n]/ray.zdi[n];
    }

    if (param.units == 'm')
      fprintf (res_file, "%7.3lf%15.7e%15.7e%15.7e%15.7e%15.7e\n",
              dv, 1.e3*zq, 1.e3*xq, 1.e3*yq, xp, yp);
    else
      fprintf (res_file, "%7.3lf%15.7e%15.7e%15.7e%15.7e%15.7e\n",
              dv, 1.e6*zq, 1.e6*xq, 1.e6*yq, xp, yp);
  }

  /* write out computed trajectories at exit plane */

  fprintf (res_file, "\n\nComputed Trajectory Data at exit plane :\n\n");

  if (param.units == 'm')
    fprintf (res_file,
    "\ndE (eV)     Zexit (mm)     Xexit (mm)     Yexit (mm)         Xslope         Yslope\n\n");
  else
    fprintf (res_file,
    "\ndE (eV)     Zexit (um)     Xexit (um)     Yexit (um)         Xslope         Yslope\n\n");

  for (n = 1; n <= ray.nti; ++n)
  {
    dv = ray.dv[n];
    xq = ray.xqf[n];
    yq = ray.yqf[n];
    zq = ray.zqf[n];
    if (ray.zdf[n] == 0.0)  xp = yp = 0.0;
    else
    {
      xp = ray.xdf[n]/ray.zdf[n];
      yp = ray.ydf[n]/ray.zdf[n];
    }

    if (param.m == 0 && ray.ydi[n] == 0.0)  yq = yp = 0.0;

    if (param.units == 'm')
      fprintf (res_file, "%7.3lf%15.6lg%15.7e%15.7e%15.7e%15.7e\n",
              dv, 1.e3*zq, 1.e3*xq, 1.e3*yq, xp, yp);
    else
      fprintf (res_file, "%7.3lf%15.6lg%15.7e%15.7e%15.7e%15.7e\n",
              dv, 1.e6*zq, 1.e6*xq, 1.e6*yq, xp, yp);
  }

  fprintf(res_file,"\n");

  /* write out computed trajectories and energies at output energy plane */

  if (ray.ienergy)
  {
    if (param.units == 'm')
    {
      fprintf (res_file,
              "\nComputed Trajectories and Energies at plane Z = %12.5f mm:\n\n",
              1.e3*ray.zenergy);
      fprintf (res_file,
      "\n         X (mm)         Y (mm)         Xslope         Yslope    Energy (eV)\n\n");
    }
    else
    {
      fprintf (res_file,
              "\nComputed Trajectories and Energies at plane Z = %12.5f um:\n\n",
              1.e6*ray.zenergy);
      fprintf (res_file,
      "\n         X (um)         Y (um)         Xslope         Yslope    Energy (eV)\n\n");
    }

    for (n = 1; n <= ray.nti; ++n)
    {
      if (ray.energyt[n] > 0.0)
      {
        if (ray.zef[n] == 0.0)  xp = yp = 0.0;
         else
         {
           xp = ray.xef[n]/ray.zef[n];
           yp = ray.yef[n]/ray.zef[n];
         }
        if (param.units == 'm')
          fprintf(res_file, "%15.7e%15.7e%15.7e%15.7e%15.5lf\n",
                  1.e3*ray.xet[n], 1.e3*ray.yet[n], xp, yp, ray.energyt[n]);
        else
          fprintf(res_file, "%15.7e%15.7e%15.7e%15.7e%15.5lf\n",
                  1.e6*ray.xet[n], 1.e6*ray.yet[n], xp, yp, ray.energyt[n]);
      }
      else  fprintf(res_file, "  (Trajectory No. %d does not pass this plane)\n", n);
    }
  }
}
