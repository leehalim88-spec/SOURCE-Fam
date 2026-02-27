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


//                             Program SOURCEA

//     For computing the optical properties of electron or ion source

// (Magnetic focusing fields are computed with the socond-order FEM programs)

// ======================================================================

    
// **********************************************************************
// **********************************************************************


                              // include files

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <ctype.h>


// **********************************************************************
// **********************************************************************


                       // global array dimensions


//   NPTS   =   9 = number of points in one second order finite element
//   NPDS   =  16 = number of partial derivatives for one element
//   NCAT   =  20 = maximum permitted number of cathode regions


const int NPTS  = 9;  
const int NPDS  = 16;
const int NCAT  = 20;


// **********************************************************************
// **********************************************************************


                         // global structures


// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct array_dimensions
{
  int imax, jmax, imm, jmm, ijm, ijmm;
  int lmax;
  int imaxl, jmaxl, jmaxl0, imml, jmml, ijml, ijmml, jmaxb;
}
arrd;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct title_data
{
  char titlee[133], titlem[133], rootm[31], keywords[48][26], keyword1[3][17];
}
title;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct cathode_data
{
  double  tc[NCAT+1], w[NCAT+1], a[NCAT+1], cjab[NCAT+1];
  double  *cj, *ci, *si, *sis, cur;
  double  *rcc, *ec, *vc, *arc, *hc;
  int     it[NCAT+1][3], num, kt, ic0;
  char    *type;
}
cathode;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct parameters_data
{
  double  eta, eps0, sktm, dv, mion, eion, vion, aion, dt, pedge;
  int     ltm;
  int     m, sym, st;
  char    root[31], eg, electron, gion, lmis, units;
}
param;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct liquid_metal_ion_emission
{
  double rtip, lprot, shape, denl, surt, fc, cur, vi, t, w, h, coef;
  int    icoef, icur;
}
lmis;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct constants_data
{
  double  e, m, pi, mu0, e0, k, h;
}
constant;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mesh_data
{
  double  *z, *r, *rcz, *rcr;
}
mesh;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct electrostatic_gun_data
{
  double  *z, *r, *v, *vrel;
  double  sl, uq, vq;
  double  *amap, *bmap, *duv;
  double  ez, er, ezz, err, ezr, vi, vcat;

  int     il, jl, ip, jp, jelax;
  int     iq, jq;
  int     *iflag, iele;
  char    *fflag;

  double  rshift;
}
ele;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct magnetic_lens_data
{
  double  *z, *r, *v;
  double  *z0, *b0, *zax, *b, *b1, *b2, *b3;
  double  sl, uq, vq;
  double  *amap, *bmap, *duv;
  double  ez, er, ezz, err, ezr, vi;
  double  zml, at, ani;
  int     il, jl, ip, jp, jl0, jp0, jmaxb;
  int     iq, jq;
  int     nsym, ksv, iaxb;
  int     *iflag, imag;
  char    *fflag;
}
mag;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mag_lens_mesh_data
{
  double  *z, *r, *rcz, *rcr;
}
meshl;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct mapping_data
{
  double a0, a1, a2, a3, a4, a5, a6, a7, a8;
  double b0, b1, b2, b3, b4, b5, b6, b7, b8;
}
map;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct ray_data
{
  double  *zint, *rint, *sint, *zct, *rct, zexit, *rexit, *sexit;
  double  *cj, *ci;
  double  zrint[3], *sem, dsem1, dsem2;
  double  cs3, cs5;
  double  zq, rq, xq, yq, thq, zdotq, xdotq, ydotq, rp;
  double  z2, x2, y2, z3, x3, y3, t0;
  int     lti, lti1, lti2, ic0, iab, lexit, itstep, recl, nstep;
  int     icutoff, ihit, iexit, jexit, kexit, iouter;
  char    *temi;
}
ray;

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

struct paraxial_ray_data
{
  double *zele, *vele, *vrre, *vze, *vzze, *vrrze;
  double *zmag, *vmag, *vrrm, *b, *bz, *bzz;
  double *svz, *svzz, *svrr, *svrrz, *sb, *sbz, *sbzz;
  double t0, zend, zcross, dcross, zchx[6], sdvv[6], cc0, cc1;
  double raexit, radexit;
  double slope;
}
parax;


// **********************************************************************
// **********************************************************************


                     // global file pointers

FILE*  dat_file;
FILE*  par_file;
FILE*  pot_file;
FILE*  con_file;
FILE*  opt_file;
FILE*  ray_file;
FILE*  mldat_file;
FILE*  mlaxb_file;
FILE*  mlpot_file;


// **********************************************************************
// **********************************************************************


                      // function prototypes


// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void read_data(int argc, char *argv[]);

    void write_heading(void);

    void open_source_files(int argc, char *argv[]);

    FILE* open_one_file(char *root, char *extension, char *mode);

    void set_physical_constants(void);

    void set_default_parameters(void);

    void set_keywords (void);

    void set_keyword1 (void);

    void check_spelling_of_keywords (void);
         void reset_ctest (char ctest[], char ctest0[], int k);
         int  check_keywords (char ctest[], int it1, int it2);

    void check_spelling_of_keyword1 (void);
         int  check_keyword1 (char ctest[], int it1, int it2);

    void set_source_array_dimensions(void);

        int  find_line(FILE *fp, char key_word[31], char line[],
             int *line_number, int *it);
        int  read_line(FILE *unit, double value[]);
        void error_message(char s[]);

    void allocate_source_memory(void);

        int  *new_int_vector( int nl, int nh);
        double *new_double_vector( int nl, int nh);
        char *new_char_vector( int nl, int nh);
        void delete_int_vector( int *p, int nl);
        void delete_double_vector( double *p, int nl);
        void delete_char_vector( char *p, int nl);

    void read_electrostatic_source_data(void);

        void read_source_title(void);

        void read_units(void);

        void read_rotational_symmetry(void);

        void read_planar_symmetry(void);

        void read_electrostatic_lens(void);

        void read_cathode_parameters(void);

        void read_gas_ion_emission(void);

        void read_liquid_metal_ion_emission(void);

        void read_magnetic_lens(void);

        void read_relativity(void);

        void read_energy_spread(void);

        void read_emission_edge_definition(void);

        void read_save_trajectories(void);

        void read_number_of_rays(void);

        void read_time_step_factor(void);

        void read_source_mesh_data(void);

            void read_one_table_data(double aux[], int m[], int n[],
                 int *ncolumn, int *nrow, FILE *unit, int imax, int jmax);
            void check_principal_mesh_numbers(int m[], int n[], int m2[], int n2[],
                 int ncolumn, int nrow, int ncolumn2, int nrow2);
            void set_source_z_and_r_coordinates(int m[], int n[],
                 int i, int j, int nrow);
            void set_mesh_point_coordinates (double z[], double r[],
                 double za, double ra, double zb, double rb, double zc, double rc,
                 double zd, double rd, double rcl, double rcr, double rct,
                 double rcb, double rc1, double rc2, double ax,
                 int ja, int jb, int ia, int ib, int imm);

                 void straight_line_or_circle_arc(double *px, double *py,
                      double x1, double y1, double x2, double y2, double rc,
                      double t, double slt);
                 double arctan2(double y, double x);

            void compact_coordinate_values(double z[], int ip, int jp,
                 int imm);
            void shift_r_coordinates(void);
            int  set_cathode_mesh_number_iab_for_ab_computation
                 (int n[], int nrow);

        void read_electrode_data(void);

            void set_flags_inside_or_adjacent_to_material
                 (int ja, int jb, int ia, int ib, int il, int jl,
                  int iflag[], int id);

         void read_source_potentials(void);

    void set_mag_lens_array_dimensions(void);

    void allocate_mag_lens_memory(void);

    void read_magnetic_lens_data(void);

    void open_mag_lens_files(void);

    void read_magnetic_lens_title(void);

    void read_axial_magnetic_fields(void);
        void calculate_derivatives(double z[], double b[], int n, double b1[]);
        void calculate_cubic_spline_coefficients (double x[], double y[],
             int n, double s[], double a[], double d[]);
        void interpolate_flux_densities (double z0[], double b0[],
             int n0, double z[], double b[], int n);

    void read_magnetic_lens_mesh_data(void);

        void set_mag_lens_z_and_r_coordinates(int m[], int n[],
             int i, int j);

    void read_polepiece_data(void);

    void read_magnetic_potentials(void);

    void initialise_variables(void);

    void set_source_and_ml_mapping_coefficients(void);

         void set_mapping_coefficients_array(double z[], double r[],
              double amap[], double bmap[], int il, int jl);

         void set_mapping_coefficients_for_one_element
              (double amap[], double bmap[], int i, int j, int il);

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void compute_trajectories_in_source(void);

    void evaluate_range_of_emission_area(void);

        void set_cumulative_lengths_on_cathode(void);
            double calculate_line_length (double x1, double y1, double x2, double y2);

        void set_cathode_fields(double v[], double ec[], double vc[]);
            void set_intersection_between_mesh_and_normal_line
                 (double *hx, double *vx, double x1, double y1,
                  double x2, double y2, double v[], int imesh);
            void set_intersection_coordinates_between_two_lines
                 (double *xc, double *yc, double x1, double y1, double x2,
                  double y2, double x3, double y3, double x4, double y4);

        void compute_current_densities_on_cathode(double ec[], double vc[]);

            double calculate_cathode_current_density(double ec, double vc,
                   int i, int l);
            void set_emission_edge(double pedge);

            void set_interval_between_two_rays(int lti);

    void set_number_of_trajectories_needed(void);

        void allocate_trajectory_memory_1(void);
        void allocate_trajectory_memory_2(int lmax);
        void free_trajectory_memory_1(void);

    void compute_cathode_current_densities(void);

    void set_initial_conditions_for_trajectories(int lti, int kk);

    void initialise_raytrace_values(void);

        void compute_electrostatic_and_magnetic_fields(double veli);

            void compute_electrostatic_field_components
                 (double veli, int *ihite);
            int  check_point_inside_mesh(double z[], double r[],
                 int ip, int jp);
            int  compute_field_components(double v[], double duv[],
                 double amap[], double bmap[], int iflag[], char fflag[],
                 double *sl, double *uq, double *vq, int iq, int jq,
                 int il, double coef);

                void transfer_z_and_r_to_u_and_v(double *uq, double *vq);
                void set_potential_derivatives_to_u_v
                     (double duv[], double v[], double amap[], double bmap[],
                      int iflag[], char fflag[], int iq, int jq, int il);
                void compute_cross_term_derivatives(double uvc[], double v[],
                     int k, int il);
                void compute_derivatives_at_vertices(double uvv[], double uvc[],
                     double v[], double amap[], double bmap[], int k, int iq, int jq,
                     int il, int lo0, int lo1, int lo2, int lo3, int lo4);

                    void set_derivatives_of_z_r_to_u_v
                         (double a[], double u, double v);
                    void set_elements_of_inverse_array(double ai[], double a[]);
                    void multiply_matrices_a_and_ai(double a[],
                         double ai[], double p[]);
                    void solve_full_matrix_equation(double a[], double b[],
                         int ll);

                void compute_derivatives_at_middle_nodes
                    (double uvm[], double uvv[], double uvc[], double v[],
                     double amap[], double bmap[], int k, int iq, int jq,
                     int il, int lo0, int lo1, int lo2, int lo3, int lo4);
                void compute_potential_and_field(double *vi, double *ez,
                     double *er, double *ezz, double *err, double *ezr,
                     double v[], double amap[], double bmap[], double duv[],
                     double uq, double vq, double coef, int iq, int jq, int il);

                    void set_shape_function_and_derivatives
                         (double an[], double an1[], double an2[], double x);
                    double compute_potential_derivatives
                         (double au[], double av[], double vx[]);

            void compute_magnetic_field_components(int *ihitm);

    void compute_trajectory_by_ps_method(int itraj);

        void set_initial_velocity_of_trajectory(int itraj);

        void compute_one_trajectory_by_ps_method(double veli);

        void compute_next_step_of_trajectory_by_ps_method(void);

            void set_acceleration_components(void);

            void calculate_intersection_point(double *x0, double *y0,
                 int *i0, double zc, double rc, double alpha, double r,
                 int j, double asign);

    void compute_trajectories_by_rk_method(void);

        void compute_one_trajectory_by_rk_method(void);

        void record_trajectory_conditions_at_exit_plane(int itraj);

        void direct_access_write(FILE *fp, int recno, int recl, double a[],
             int is, int ie);

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

void compute_optical_properties(void);

    void compute_paraxial_properties(void);

        void set_potentials_and_derivatives_on_axis(void);

        void compute_paraxial_rays(void);

            void set_axial_derivatives_of_potentials
                 (double z[], double v[], double v1[],
                  double s[], double t[], double u[], int n);
            void set_axial_b_from_vector_potential(void);
            void set_spline_coefficient(double z[], double v[], double s[],
                 int n, double t[], double u[]);

            void compute_one_paraxial_ray(double *rp, double *zp,
                 double *sp, double *rpdot);

                void interpolate_fields(double *vi, double z[], double v[],
                     double s[], int *ja);
                void solve_paraxial_motion_equation(double *signdot);

                    int  compute_next_step_of_paraxial_ray
                         (double h, double *signs);
                    void acceleration_components_for_paraxial_ray
                         (double *h, int *jele, int *jmag);

    void compute_spherical_aberration(void);

        void evaluate_third_and_fifth_spherical_ab(double zx[], double slg[]);

            void least_fit_polynomial(double z[], double s[], double a[],
                 int l, int n);

    void compute_chromatic_aberration(void);

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

void write_out_results(void);

    void write_out_optical_properties(void);



// **********************************************************************
// **********************************************************************


                           // main function

int main(int argc, char *argv[])

{
  read_data(argc, argv);

  compute_trajectories_in_source();

  compute_optical_properties();

  write_out_results();

  return (0);

}


// **********************************************************************
// **********************************************************************


                      // Step 1 - Read the Data


void read_data(int argc, char *argv[])

{
  int jmax;

  write_heading();

  open_source_files(argc, argv);

  printf("\nStep 1 - Reading Data\n\n");

  set_physical_constants();

  set_default_parameters();

  set_keywords ();

  set_keyword1 ();

  check_spelling_of_keywords ();

  check_spelling_of_keyword1 ();

  set_source_array_dimensions();

  allocate_source_memory();

  read_electrostatic_source_data();

  read_magnetic_lens_data();

  initialise_variables();

  set_source_and_ml_mapping_coefficients();

  /* if save trajectories on, set maximum permisible step number ray.nstep */

  if (param.st)
  {
    jmax      = (param.m && mag.iaxb == 0) ? ele.jl+mag.jl : ele.jl;
    ray.nstep = (int)(10./param.dt)*jmax;

  }

}


// **********************************************************************
// **********************************************************************


void write_heading(void)

{
  printf( "\n\n");

  printf( "     ******************************************************************\n");
  printf( "     *                                                                *\n");
  printf( "     *                          SOURCE V2.0                           *\n");
  printf( "     *                                                                *\n");
  printf( "     * Electron and Ion Source Design Software Using Second-Order FEM *\n");
  printf( "     *                                                                *\n");
  printf( "     *  Copyright (C) Munro's Electron Beam Software Ltd  April 2002  *\n");
  printf( "     *                                                                *\n");
  printf( "     ******************************************************************\n");

  printf( "\n\n");

  printf( "     Program SOURCEA   For Computing Optical Properties (Aberrations)\n");
  printf( "     ---------------   ----------------------------------------------\n");
  printf( "                       of Electron or Ion Sources\n");
  printf( "                       --------------------------\n");

  printf( "\n\n");
}


// **********************************************************************
// **********************************************************************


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
  par_file = open_one_file (param.root, "par", "r");
  pot_file = open_one_file (param.root, "pot", "r");
  con_file = open_one_file (param.root, "con", "r");
  opt_file = open_one_file (param.root, "opt", "w");

  /* set the default name of title as root filename */

  strcpy (title.titlee, param.root);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void set_physical_constants(void)

{
  constant.e    = 1.6021892e-19;          /* electron charge */
  constant.m    = 9.109534e-31;           /* electron mass   */
  constant.pi   = 4.0*atan(1.0);          /* 3.1415926 */
  constant.mu0  = 4.e-7*constant.pi;      /* permeability in free space */
  constant.e0   = 8.85418782e-12;         /* permittivity in vacuum */
  constant.k    = 1.380662e-23;           /* Boltzmann constant */
  constant.h    = 6.626176e-34;           /* Planck constant */

}


// **********************************************************************
// **********************************************************************
  

void set_default_parameters(void)

{
  double c;

  c            = 2.99792458e8;           /* speed of light (m/sec) */

  param.eta    = constant.e/constant.m;  /* charge / mass of electron */
  param.eps0   = param.eta/(2.0*c*c);    /* relativistic correction constant */

  param.eion   = 1.0;     /* charge of liquid metal ion = 1 */
  param.mion   = 56.0;    /* mass of liquid metal ion = 56 */

  cathode.num   = 1;      /* number of sections of cathode  = 1 */
  cathode.it[1][1] = 1;   /* mesh element number specifying emission area */
  cathode.it[1][2] =1000; /* mesh element number specifying emission area to 1000 */
  cathode.tc[0] = 300.0;  /* cathode temperature (degrees K) */
  cathode.tc[1] = 300.0;  /* cathode temperature (degrees K) */
  cathode.w[0]  = 4.5;    /* work function (eV)              */
  cathode.w[1]  = 4.5;    /* work function (eV)              */
  cathode.a[0]  = 120.e4; /* Richardson constant (A/m**2/K)  */
  cathode.a[1]  = 120.e4; /* Richardson constant (A/m**2/K)  */
  cathode.kt    = 40;     /* number of intervals in one semi-element on cathode */

  param.sym   = 1;      /* integer specifying rotational symmetry = 1 */

  param.st    = 1;      /* integer for saving trajectories (1 = on) */

  param.m     = 0;      /* integer specifying mag-lens (0 = none) */
  mag.zml     = 0.0;    /* displacement of mag lens */
  mag.at      = 0.0;    /* excitation of mag lens   */
  mag.iaxb    = 0;      /* axial magnetic flux densities (0 = off) */

  param.eg       = 'n'; /* char specifying electron or gas ion emission ('n' = none) */
  param.electron = 'n'; /* char specifying electron emission ('n' = none) */
  param.gion     = 'n'; /* char specifying gas ion emission ('n' = none) */
  param.lmis     = 'n'; /* char specifying liquid metal ion emission ('n' = none) */

  param.units = 'm';    /* char specifying units ('m' = mm, 'u' = um) */

  arrd.lmax   = 500;   /* number of permitted trajectories */
  param.ltm   = 30;    /* number of trajectories reaching the exit plane */
  param.dt    = 0.33;  /* time control factor    */
  param.pedge = 0.99;  /* definition of emission edge */

  param.sktm  = sqrt(constant.k*cathode.tc[1]/constant.m); /* sqrt(kt/m)    */
  param.dv    = param.sktm*param.sktm/param.eta;           /* energy spread */

  lmis.h      = 2.72;   /* heat of evaporation = 2.72 eV */
  lmis.vi     = 6.0;    /* ionisation potential = 6 eV */
  lmis.t      = 303.0;  /* temperature of LMIS emitter = 303 degrees K */
  lmis.w      = 4.1;    /* work function = 4.1 eV */
  lmis.coef   = 1.e12;  /* lmis coefficient (A/m**2) */

}


// **********************************************************************
// **********************************************************************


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
  strcpy( title.keywords[47], "cathode current density");
  strcpy( title.keywords[48], "mesh");
}


// **********************************************************************
// **********************************************************************


void set_keyword1 (void)

{
  strcpy( title.keyword1[1],  "rays");
  strcpy( title.keyword1[2],  "time step factor");

}


// **********************************************************************
// **********************************************************************


void check_spelling_of_keywords (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while (fgets (ctest0, 132, dat_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keywords (ctest, 1, 48);

    if (strlen(ctest) == 0) continue;

    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .dat file\n",line);
      exit(1);
    }
    else if (icheck == 48)  break;
  }

  if (icheck != 48)
  error_message("Keyword MESH has not been specified in .dat file");

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void check_spelling_of_keyword1 (void)

{
  char ctest0[133], ctest[133];
  int  line = 0, icheck;

  while (fgets (ctest0, 132, con_file) != NULL)
  {
    ++line;
    reset_ctest (ctest, ctest0, 132);
    icheck = check_keyword1 (ctest, 1, 2);

    if (strlen(ctest) == 0) continue;

    if (icheck == 0)
    {
      printf ("\nWrong spelling of Keyword at Line %d in .con file\n",line);
      exit(1);
    }
  }

  rewind (con_file);

}


// **********************************************************************
// **********************************************************************


int check_keyword1 (char ctest[], int it1, int it2)

{
  int  i, k = 0, length;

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


// **********************************************************************
// **********************************************************************


/* set_source_array_dimensions for setting the array dimensions */
/* from input data file dat_file                                */

void set_source_array_dimensions (void)

{
  int    nvalues, line_number = 0;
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
  arrd.ijm  = arrd.imax*arrd.jmax; /* maximum total mesh line number */
  arrd.ijmm = arrd.imm*arrd.jmm;   /* maximum total mesh point number */

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


/* error_message for writing an error message and terminating the program */


void error_message(char s[])

{
  printf ("\nError - ");
  printf (s);
  printf ("\n");
  exit (1);

}


// **********************************************************************
// **********************************************************************


/* allocate_source_memory for allocating memory dynamically for source arrays */

void allocate_source_memory(void)

{

  printf ("Allocating memory for arrays\n");

  /* arrays related to the cathode */

  cathode.cj   = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.ci   = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.si   = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.sis  = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.arc  = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.hc   = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.ec   = new_double_vector (0, cathode.kt*arrd.imm+1);
  cathode.vc   = new_double_vector (0, cathode.kt*arrd.imm+1);

  cathode.rcc  = new_double_vector (0, arrd.imm+1);
  cathode.type = new_char_vector (0, cathode.kt*arrd.imm+1);

  ray.sem   = new_double_vector (0, arrd.imm+1);

  /* arrays related to the electrostatic source */

  mesh.z   = new_double_vector (0, arrd.ijm+1);
  mesh.r   = new_double_vector (0, arrd.ijm+1);
  mesh.rcz = new_double_vector (0, arrd.ijm+1);
  mesh.rcr = new_double_vector (0, arrd.ijm+1);

  ele.z    = new_double_vector (0, arrd.ijmm+1);
  ele.r    = new_double_vector (0, arrd.ijmm+1);
  ele.v    = new_double_vector (0, arrd.ijmm+1);
  ele.vrel = new_double_vector (0, arrd.ijmm+1);

  ele.amap = new_double_vector (0, arrd.ijm*NPTS+1);
  ele.bmap = new_double_vector (0, arrd.ijm*NPTS+1);
  ele.duv  = new_double_vector (0, arrd.ijm*NPDS+1);

  ele.fflag = new_char_vector (0, arrd.ijm+1);
  ele.iflag = new_int_vector (0, arrd.ijm+1);

  /* electrostatic arrays used in computing the paraxial motion equation */

  parax.zele  = new_double_vector (0, arrd.jmm+1);
  parax.vele  = new_double_vector (0, arrd.jmm+1);
  parax.vrre  = new_double_vector (0, arrd.jmm+1);
  parax.vze   = new_double_vector (0, arrd.jmm+1);
  parax.vzze  = new_double_vector (0, arrd.jmm+1);
  parax.vrrze = new_double_vector (0, arrd.jmm+1);

  parax.svz   = new_double_vector (0, arrd.jmm+1);
  parax.svzz  = new_double_vector (0, arrd.jmm+1);
  parax.svrr  = new_double_vector (0, arrd.jmm+1);
  parax.svrrz = new_double_vector (0, arrd.jmm+1);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void delete_int_vector( int *p, int nl)
{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void delete_double_vector( double *p, int nl)
{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void delete_char_vector( char *p, int nl)
{
  free( (void *)(p+nl) );
}


// **********************************************************************
// **********************************************************************


void  read_electrostatic_source_data(void)

{
  read_source_title();

  read_units();

  read_rotational_symmetry();

  read_planar_symmetry();

  read_electrostatic_lens();

  read_cathode_parameters();

  read_gas_ion_emission();

  read_liquid_metal_ion_emission();

  read_magnetic_lens();

  read_relativity();

  read_energy_spread();

  read_emission_edge_definition();

  read_save_trajectories();

  read_time_step_factor();

  read_number_of_rays();

  read_source_mesh_data();

  read_electrode_data();

  read_source_potentials();

}


// **********************************************************************
// **********************************************************************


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

    /* find first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    for (i = i1; i <= length; ++i)
    title.titlee[i-i1] = line[i];
    title.titlee[length-i1+1] = '\n';
  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_units for reading the basic unit is millimetres or microns */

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
    else if (strncmp(term, "micron", 2) == 0)  param.units = 'u';
    else error_message ("UNIT can only be specifies as mm or microns");

  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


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

    /* find first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    if (length-i1 < 3 || length-i1 > 4)
    error_message ("RELATIVITY can only be specifies as ON or OFF");
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    term[3]  = '\0';
    if (strncmp(term, "off", 3) == 0) param.eps0 = 0.0;

  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_rotational_symmetry for reading if this is a rotational symmetric system */

void read_rotational_symmetry(void)

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  /* find a line starting with "rotational symmetry" */

  ifound = find_line(dat_file, "rotational symmetry", line, &line_number, &it);

  if (ifound)  param.sym = 1;

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_planar_symmetry for reading if this is a planar symmetric system */

void read_planar_symmetry(void)

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  /* find a line starting with "planar symmetry" */

  ifound = find_line(dat_file, "planar symmetry", line, &line_number, &it);

  if (ifound)  param.sym = 0;

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_electrostatic_lens for reading if this is a source or a lens */

void read_electrostatic_lens(void)

{
  int  it, ifound ;
  char line[133];
  int  line_number = 0;

  /* find a line starting with "electrostatic lens" */

  ifound = find_line(dat_file, "electrostatic lens", line, &line_number, &it);

  if (ifound)  error_message ("This Program can only deal with a source not a lens");

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


void read_cathode_parameters(void)

{
  int    i, i1, it, it0, it1, it2, it3, it4, ifound, ifound0, ifound1, ifound2,
         ifound3, ifound4, nindex0, nindex1, nindex2, nindex3, nindex4, nread;
  int    num = 0, l, n, ic1[NCAT+1], ic2[NCAT+1], icx[NCAT+1], n0[NCAT+1],
         l0 = 1, ic0, line_number = 0, ln0, nvalues;
  char   line[133];
  double value[50], tc[NCAT+1], w[NCAT+1], a[NCAT+1], cjab[NCAT+1];

  /* find a line starting with "cathode" */

  ifound = find_line(dat_file, "cathode", line, &line_number, &it);

  if (ifound)
  {
    param.eg       = 'y';
    param.electron = 'y';

    do
    {

      /* find a line starting with "region"                              */
      /* the default value was one region containing whole left boundary */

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

        if ((num == 1 && nvalues != 0 && nvalues != 2) || (num > 1 && nvalues != 2))
          error_message ("REGION should be specified by two integers");

        if (nvalues == 2)
        {
          ic1[num] = (int)value[1];
          ic2[num] = (int)value[2];
        }

        tc[num]   = tc[num-1];
        w[num]    = w[num-1];
        a[num]    = a[num-1];
        cjab[num] = 0.0;

        /* find a line starting with "temperature" */
        /* the default value was 300 degrees K     */

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;

        ifound1 = find_line(dat_file, "temperature", line, &line_number, &it1);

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
            error_message("TEMPERATURE should be specified by one parameter");
          tc[num] = value[1];
        }

        /* find a line starting with "work function" */
        /* the default value was 4.5 eV              */

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;

        ifound2 = find_line(dat_file, "work function", line, &line_number, &it2);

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
            error_message("WORK FUNCTION should be specified by one parameter");
          w[num] = value[1];
        }

        /* find a line starting with "richardson constant" */
        /* the default value was 120 A/cm2                 */

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;

        ifound3 = find_line(dat_file, "richardson constant", line, &line_number, &it3);

        nindex3 = 0;
        nvalues = 0;
        if (ifound3)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf (line+it3+nindex3, "%lg%n", &value[i], &i1);
            if (nread < 1) break;
            nindex3 += i1;
            ++nvalues;
          }
          if (nvalues != 1)
            error_message("RICHARDSON CONSTANT should be specified by one parameter");
          a[num] = 1.e4*value[1];
        }

        /* find a line starting with "emission ability" */

        rewind (dat_file);
        for (i = 1; i <= ln0; ++i)
        read_line (dat_file, value);
        line_number = ln0;

        ifound4 = find_line(dat_file, "emission ability", line, &line_number, &it4);

        nindex4 = 0;
        nvalues = 0;
        if (ifound4)
        {
          for (i = 1; i <= 2; ++i)
          {
            nread = sscanf (line+it4+nindex4, "%lg%n", &value[i], &i1);
            if (nread < 1) break;
            nindex4 += i1;
            ++nvalues;
          }
          if (nvalues != 1)
            error_message("EMISSION ABILITY should be specified by one parameter");
          cjab[num] = 1.e4*value[1];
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
    cathode.num = num;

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
      cathode.tc[n]    = tc[n0[n]];
      cathode.w[n]     = w[n0[n]];
      cathode.a[n]     = a[n0[n]];
      cathode.cjab[n]  = cjab[n0[n]];
      cathode.it[n][1] = 2*ic1[n0[n]] - 1;
      cathode.it[n][2] = 2*ic2[n0[n]] - 1;
    }

    param.sktm  = sqrt(constant.k*cathode.tc[1]/constant.m);
    param.dv    = param.sktm*param.sktm/param.eta;
  }

  /* if num > 1, check if emission regions are separated each other */

  if (num > 1)
  for (n = 1; n < num; ++n)
  if (cathode.it[n][1] != cathode.it[n+1][2])
  error_message("Program SOURCEA cannot handle separated emission regions");

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_gas_ion_emission for reading the parameters of gas ion emission */
/* the default value was none                                           */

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
    if (param.eg == 'n') error_message
    ("Gas Ion Emission needs specification of CAHTODE parameters");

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

    param.gion      = 'y';
    param.electron  = 'n';
    param.eion      = value[1];
    param.mion      = value[2];

    constant.e *= param.eion;
    constant.m *= 1836.0 * param.mion;
    param.aion = value[3];
    param.vion = value[4];
    param.eta  = constant.e / constant.m;
    c          = 2.99792458e8;
    param.eps0 = param.eta / (2.0*c*c);
    param.sktm = sqrt(constant.k*cathode.tc[1]/constant.m);
    param.dv   = param.sktm*param.sktm/param.eta;

  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_liquid_metal_ion_emission for reading the parameters of lmis */
/* the default value was none                                        */

void read_liquid_metal_ion_emission(void)

{
  int    i, i1, it, it0, it1, it2, it3, it4, it5, it6, it7, it8, it9;
  int    ifound, ifound0, ifound1, ifound2, ifound3, ifound4, ifound5,
         ifound6, ifound7, ifound8, ifound9, length, nread, nindex;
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

    if (param.eg == 'y') error_message
    ("Liquid Metal Ion Emission conflict with Electron or Gas Ion Emission");

    if (param.gion == 'y') error_message
    ("Liquid Metal Ion Emission conflict with Gas Ion Emission");

    if (param.sym == 0) error_message
    ("Liquid metal ion emission source cannot be a planar symmetrical system");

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

    /* find a line starting with "ionisation potential" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    ifound2 = find_line(dat_file, "ionisation potential", line, &line_number, &it2);

    nindex = 0;
    nvalues = 0;

    if (ifound2)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it2+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("IONISATION POTENTIAL should be specified by one value");
      lmis.vi = value[1];
    }
    else
    {
      rewind (dat_file);
      for (i = 1; i <= lm; ++i)
      read_line (dat_file, value);

      /* find a line starting with "ionization potential" */

      ifound3 = find_line(dat_file, "ionization potential", line, &line_number, &it3);

      nindex = 0;
      nvalues = 0;

      if (ifound3)
      {

        for (i = 1; i <= 2; ++i)
        {
          nread = sscanf (line+it3+nindex, "%lg%n", &value[i], &i1);
          if (nread < 1) break;
          nindex += i1;
          ++nvalues;
        }
    
        if (nvalues != 1)  error_message
                           ("IONIZATION POTENTIAL should be specified by one value");
        lmis.vi = value[1];
      }
    }

    /* find a line starting with "temperature" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    ifound4 = find_line(dat_file, "temperature", line, &line_number, &it4);

    nindex = 0;
    nvalues = 0;

    if (ifound4)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it4+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("TEMPERATURE should be specified by one value");
      lmis.t = value[1];
    }

    /* find a line starting with "work function" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    ifound5 = find_line(dat_file, "work function", line, &line_number, &it5);

    nindex = 0;
    nvalues = 0;

    if (ifound5)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it5+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("WORK FUNCTION should be specified by one value");
      lmis.w = value[1];
    }

    /* find a line starting with "heat of evaporation" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    ifound6 = find_line(dat_file, "heat of evaporation", line, &line_number, &it6);

    nindex = 0;
    nvalues = 0;

    if (ifound6)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it6+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("HEAT OF VAPORATION should be specified by one value");
      lmis.h = value[1];
    }

    /* find a line starting with "lmis coefficient" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    lmis.icoef = 0;
    ifound7 = find_line(dat_file, "lmis coefficient", line, &line_number, &it7);

    nindex = 0;
    nvalues = 0;

    if (ifound7)
    {

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it7+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("LMIS COEFFICIENT should be specified by one value");
      lmis.coef = 1.e4*value[1];
      lmis.icoef = 1;
    }


    /* find a line starting with "emission current" */

    rewind (dat_file);
    for (i = 1; i <= lm; ++i)
    read_line (dat_file, value);

    lmis.icur = 0;
    ifound8 = find_line(dat_file, "emission current", line, &line_number, &it8);

    nindex = 0;
    nvalues = 0;

    if (ifound8)
    {

      if (lmis.icoef) error_message
        ("LMIS Coefficient and Emission Current cannot be both specified");

      for (i = 1; i <= 2; ++i)
      {
        nread = sscanf (line+it8+nindex, "%lg%n", &value[i], &i1);
        if (nread < 1) break;
        nindex += i1;
        ++nvalues;
      }
    
      if (nvalues != 1)  error_message
                         ("EMISSION CURRENT should be specified by one value");
      lmis.cur  = 1.e-6*value[1];
      lmis.icur = 1;
    }

    if (lmis.icoef == 0 && lmis.icur == 0)
    error_message("Either LMIS Coefficient or Emission Current not specified");

    /* When the emission current is fixed in the input file (dat_file) */
    /* read the LMIS coefficieints from par_file                       */

    if (lmis.icur)
    {
      do
      {
        /* find line starting with "LMIS Coefficient" */

        rewind (par_file);

        ifound9 = find_line(par_file, "lmis coefficient", line, &line_number, &it9);

        if (ifound9)
        {
          length = strlen(line);
          sscanf (line+length-11, "%lg%n", &value[1], &i1);
          lmis.coef = 1.e4*value[1];
          break;
        }
      }
      while (1);

      if (ifound9 == 0) error_message("LMIS Coefficient not found in file .par");

    }

    /* reset some parameters */

    constant.e *= param.eion;
    constant.m *= 1836.0 * param.mion;
    c           = 2.99792458e8;
    param.eta   = constant.e / constant.m;
    param.eps0  = param.eta / (2.0*c*c);

    param.sktm  = 0.0;

  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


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
    /* for planar symmetry case, magnetic lens field is not allowed */

    if (param.sym == 0)
      error_message ("Program cannot handle planar source with magnetic lens");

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
    /* the default value was zml = 0        */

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
    /* the default value was at = 0           */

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

  /* for planar symmetry case, magnetic lens field is not allowed */

    if (param.sym == 0)
      error_message ("Program cannot handle planar source with magnetic lens");

}


// **********************************************************************
// **********************************************************************


/* read_energy_spread for reading initial energy spread from the source */

void read_energy_spread(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "energy spread" */

  ifound = find_line(dat_file, "energy spread", line, &line_number, &it);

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
    error_message("ENERGY SPREAD should be specified by one parameter");

    param.dv = (double)value[1];
  }
  else if (param.lmis == 'y')  error_message
       ("ENERGY SPREAD should be specified for Liquid Metal Ion Emission");

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


/* read_time_step_factor for reading the time step control factor */
/* in computing the trajectories                                  */

void read_time_step_factor(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "time step factor" */

  ifound = find_line(con_file, "time step factor", line, &line_number, &it);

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

  rewind (con_file);

}


// **********************************************************************
// **********************************************************************


/* read_number_of_rays for reading the number of rays */
/* used in computing aberration coefficients          */

void read_number_of_rays(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "rays" */

  ifound = find_line(con_file, "rays", line, &line_number, &it);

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
    error_message("TRAJECTORY NUMBER should be specified by one parameter");

    param.ltm = (int)value[1];

    if (param.ltm > arrd.lmax)
    error_message("TRAJECTORY NUMBER exceeds the maximum permissible value");
  }

  rewind (con_file);

}


// **********************************************************************
// **********************************************************************


/* read_emission_edge_definition for reading the definition of emission edge */
/* as the ratio (current in emission area / total current)                   */

void read_emission_edge_definition(void)

{
  int    i, i1, it, ifound, nread, nindex = 0;
  char   line[133];
  int    line_number = 0, nvalues = 0;
  double value[3];

  /* find a line starting with "emission edge definition" */

  ifound = find_line(dat_file, "emission edge definition", line, &line_number, &it);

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
    error_message("EMISSION EDGE DEFINITION should be specified by one parameter");

    param.pedge = (double)value[1];
  }

  rewind (dat_file);

}
 

// **********************************************************************
// **********************************************************************


void read_save_trajectories(void)

{
  int  i, i1, it, ifound, length;
  char line[133], term[5];
  int  line_number = 0;

  /* find a line starting with "save trajectories" */

  ifound = find_line(dat_file, "save trajectories", line, &line_number, &it);

  if (ifound)
  {
    length = strlen(line);

    /* find first non-blank character */

    for (i1 = it+1; i1 <= length; ++i1)
    if (!isspace ( (int)line[i1])) break;

    if (length-i1 < 3 || length-i1 > 4)
    error_message ("SAVE TRAJECTORIES can only be specifies as ON or OFF");
    for (i = i1; i <= length; ++i)
    term[i-i1] = (char)tolower((int)line[i]);

    term[3]  = '\0';
    param.st = (strcmp(term, "off") == 0) ? 0 : 1;

  }

  rewind (dat_file);

}


// **********************************************************************
// **********************************************************************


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


void  read_source_mesh_data(void)

{
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, ipjp, iaxis, i1, i2, ii;
  int    line_number = 0, *m, *n, *m2, *n2, ncur;
  double rc, zc0, zc, signrc, zcat;
  int    ifound, it;
  char   line[133];

  /* allocate arrays m, n, m2, n2 */

  m  = new_int_vector (0, arrd.jmax);
  n  = new_int_vector (0, arrd.imax);
  m2 = new_int_vector (0, arrd.jmax);
  n2 = new_int_vector (0, arrd.imax);

  /* find a line starting with "mesh" */

  ifound = find_line(dat_file, "mesh", line, &line_number, &it);

  if (!ifound)  error_message("cannot find MESH as the beginning of FE mesh tables");

  /* read mesh.z[] = z-coordinates at principal mesh points */

  read_one_table_data(mesh.z,  m,  n,  &ncolumn,  &nrow, dat_file,
                      arrd.imax, arrd.jmax);

  /* read mesh.r[] = r-coordinates at principal mesh points */

  read_one_table_data(mesh.r, m2, n2, &ncolumn2, &nrow2, dat_file,
                      arrd.imax,arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data(mesh.rcz, m2, n2, &ncolumn2, &nrow2, dat_file,
                      arrd.imax, arrd.jmax);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read mesh.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data(mesh.rcr, m2, n2, &ncolumn2, &nrow2, dat_file,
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

  ncur = nrow;
  zcat = -1.e6;
  for (k = 1; k <= cathode.num; ++k)
  for (i = 1; i <= nrow; ++i)
  if (n[i] >= (cathode.it[k][1]+1)/2 && n[i] <= (cathode.it[k][2]+1)/2)
  {
    if (mesh.rcz[i] > 0.0 && zcat < mesh.z[i])
    {
      zcat = mesh.z[i];
      ncur = i+1;
    }
  }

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

  ipjp = ele.ip*ele.jp;
  for (i = ele.ip; i <= ipjp; i += ele.ip)  ele.r[i] = 0.0;

  /* set cathode.rcc = radii of curvature at each mesh point on cathode surface */

  for (i = 1; i < nrow; ++i)
  {
    i1 = 2*n[i] - 1;
    i2 = 2*n[i+1] - 1;
    for (ii = i1; ii < i2; ++ii)  cathode.rcc[ii] = mesh.rcz[i];
  }
  cathode.rcc[ele.ip] = mesh.rcz[nrow-1];

  /* for liquid metal ion emission set emission region of cathode */

  if (param.lmis == 'y')
  {
    cathode.num = 1;
    for (i = 1; i < ele.ip; ++i)
    if (ele.r[i] > ele.r[i+1])
    {
      cathode.it[1][1] = i;
      cathode.it[1][2] = ele.ip;
      break;
    }
  }

  /* if cathode.it[1][2] is greater than ele.ip, set cathode.it[1][2] = ele.ip */

  if (cathode.it[1][2] > ele.ip) cathode.it[1][2] = ele.ip;

  /* if cathode.it[1][2] is less than ele.ip, write error message */

  if (cathode.it[1][2] < ele.ip)
    error_message ("Program SOURCEA cannot handle hollow beam source!");

  /* set cathode mesh number ray.iab specifying the range             */
  /* of emission area with either one flat plane or one arc of circle */

  ray.iab = set_cathode_mesh_number_iab_for_ab_computation(n, nrow);

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

}


// **********************************************************************
// **********************************************************************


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
    if (param.units == 'u')  aux[(j-1)*imax + *nrow] = 1.e-6 * value[j+1];
      else  aux[(j-1)*imax + *nrow] = 1.e-3 * value[j+1];
  }

  delete_double_vector (value, 0);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


/* set_source_z_and_r_coordinates for setting z and r coordinates */
/* in the principal mesh block                                    */
/* m[]     = principal mesh line numbers in z direction           */
/* n[]     = principal mesh line numbers in r direction           */


void set_source_z_and_r_coordinates(int m[], int n[],
     int i, int j, int nrow)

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

  set_mesh_point_coordinates (ele.z, ele.r, zba, rba, zaa, raa, zbb, rbb,
    zab, rab, rcl, rcr, rct, rcb, rc1, rc2, ax, ja, jb, ia, ib, arrd.imm);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


/* set_mesh_point_coordinates for setting z and r coordinates         */
/* inside the block using Coons patch                                 */
/* a, b, c, d are lower-left, upper-left, lower-right and upper-right */
/* vertices respectively                                              */
/* rcl, rcr, rct, rcb are radii of curvature for left, right, upper   */
/* and lower boundaries respectively                                  */
/* rc1, rc2 are radii of curvature for left and right boundaries near */
/* the axis                                                           */
/* ax is the exponential factor                                       */


void  set_mesh_point_coordinates (double z[], double r[],
      double za, double ra, double zb, double rb, double zc, double rc,
      double zd, double rd, double rcl, double rcr, double rct,
      double rcb, double rc1, double rc2, double ax,
      int ja, int jb, int ia, int ib, int imm)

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
       u  = (rx-rc1)/rc21;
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


// **********************************************************************
// **********************************************************************


/* straight_line_or_circle_arc for setting the x and y values */
/* for either a straight line or a circle arc                 */


void straight_line_or_circle_arc(double *px, double *py,
     double x1, double y1, double x2, double y2, double rc,
     double t, double slt)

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


// **********************************************************************
// **********************************************************************


double arctan2(double y, double x)

{
  double t;

  if (y == 0.0 && x == 0.0)  t = 0.0;
  else if (y == 0.0)  t = (x > 0.0) ? 0.0 : constant.pi;
       else t = atan2(y, x);

  return t;

}


// **********************************************************************
// **********************************************************************


/* compact_coordinate_values for compacting coordinate values in array z[] */


void compact_coordinate_values(double z[], int ip, int jp, int imm)

{
  int i, j, k, l;

  /*  compact values from z[imm*jmm] into z[ip*jp]  */

  k = 0;
  for (j = 1; j <= jp; ++j)
  {
    l = (j-1) * imm;
    for (i = 1; i <= ip; ++i)  z[++k] = z[++l];
  }

}


// **********************************************************************
// **********************************************************************


/* function to shift ele.r[] coordinates so they are all positive */
/* the required shift is stored in ele.rshift                     */

void shift_r_coordinates()
{
  int    i, n;
  double rmin;

    /* find minimum value of ele.r[] */ 

  n = ele.ip * ele.jp;

  rmin = ele.r[1];

  for (i=1; i<=n; ++i)
    if (ele.r[i] < rmin)  rmin = ele.r[i];

  /* set ele.rshift = shift required to make all values of ele.r[] */
  /*                  positive                                     */

  ele.rshift = (rmin < 0.0) ?  -rmin:  0.0;

  /* apply ele.rshift to all values of ele.r[] */

  for (i=1; i<=n; ++i)  ele.r[i] += ele.rshift;

}


// **********************************************************************
// **********************************************************************


/* set_cathode_mesh_number_iab_for_ab_computation for specifying the range */
/* of emission area with either one flat plane or one arc of circle        */

int set_cathode_mesh_number_iab_for_ab_computation(int n[], int nrow)

{
  int    iab, i, n1;
  double ctc, ct0, ct, rcc, dz, dr, dl;

  /* set ctc = cosine of cathode surface angle at position mesh.(nrow-1) */
  /*     rcc = cathode radius of curvature at position mesh.(nrow-1)     */

  n1  = nrow - 1;
  rcc = mesh.rcz[n1];
  if (rcc == 0.0)
  {
    dz = mesh.z[nrow] - mesh.z[n1];
    dr = mesh.r[nrow] - mesh.r[n1];
    dl = sqrt(dz*dz + dr*dr);
    ctc = dr / dl;
  }
  else
  {
    dr  = mesh.r[nrow] - mesh.r[n1];
    dz  = rcc*rcc - dr*dr;
    if (dz < 0.0)  error_message ("Cathode radius of curvature too small");
    else  dz = sqrt(dz);
    ctc = (rcc > 0.0) ? -fabs(dz/rcc) : fabs(dz/rcc);
  }

  /* loop along the cathode to check if the cathode surface angle                 */
  /* or radius of curvature has changed and then specify the mesh line number iab */

  iab = n[n1];
  ct0 = ctc;
  for (i = n1; i >= 1; --i)
  {
    if (mesh.rcz[i] == 0)
    {
      dz = mesh.z[i+1] - mesh.z[i];
      dr = mesh.r[i+1] - mesh.r[i];
      dl = sqrt(dz*dz + dr*dr);
      ct = dr / dl;
      if (fabs(ct-ct0) > 0.05)  break;
      else iab = n[i];
      ct0 = ct;
    }
    else if (mesh.rcz[i] != rcc) break;
         else iab = n[i];
  }

  if (iab < (cathode.it[cathode.num][1]+1)/2) iab = (cathode.it[cathode.num][1]+1)/2;

  return iab;

}


// **********************************************************************
// **********************************************************************


void read_electrode_data(void)

{
  int    i, j, k, ia, ib, ja, jb, ia2, ib2, ja2, jb2, ipjp, iljl, nvalues;
  double value[50], ve;

  /* initialise ele.v to zero, where v means potentials on internal mesh points */
  /* i.e. the number of total internal mesh points is (ele.ip-1)*(ele.jp-2)     */

  ipjp = ele.ip * ele.jp;
  for (i = 1; i <= ipjp; ++i)  ele.v[i] = 0.0;

  /* initialise ele.iflag to zero */

  iljl = ele.il*ele.jl;
  for (i = 1; i <= iljl; ++i)  ele.iflag[i] = 0;

  /* initialise ele.jelax (position of the electrodes on axis) to zero */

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
    ve = value[5];

    /* set jelax, if the electrode is on axis */

    if (ib == ele.il+1 && ja > ele.jelax)  ele.jelax = ja;

    /* set appropriate values of v                                          */
    /* ja2,jb2,ia2,ib2 are internal mesh point numbers specifying electrode */

    ja2 = (ja == 1) ? 1 : ja + ja - 2;
    jb2 = (jb == ele.jl+1) ? ele.jp - 2 : jb + jb -2;
    ia2 = (ia == 1) ? 1 : ia + ia - 2;
    ib2 = ib + ib - 2;

    for (j = ja2; j <= jb2; ++j)
    {
      k = (j-1)*(ele.ip-1);
      for (i = ia2; i <= ib2; ++i)  ele.v[k+i] = ve;
    }

    /* set iflag for the elements inside and adjacent to the electrode */

    set_flags_inside_or_adjacent_to_material
      (ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 0);
  }

  /* read each line specifying the dielectrics data */

  while (1)
  {
    nvalues = read_line (dat_file, value);
    if (nvalues == 0) break;

    if (nvalues != 5) error_message ("Wrong in dielectrics data");
    ja = (int)value[1];
    jb = (int)value[2];
    ia = (int)value[3];
    ib = (int)value[4];

    /* set iflag for the elements inside and adjacent to the dielectrics */

    set_flags_inside_or_adjacent_to_material
      (ja, jb, ia, ib, ele.il, ele.jl, ele.iflag, 1);
  }

}


// **********************************************************************
// **********************************************************************


void set_flags_inside_or_adjacent_to_material
     (int ja, int jb, int ia, int ib, int il, int jl,
      int iflag[], int id)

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
    for (k = k1; k <= k2; ++k) iflag[k] = (id == 0) ? 10 : 11;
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

  if (ib < il)  for (k = kc+1; k <= kd+1; k += il) iflag[k] += 3;

}


// **********************************************************************
// **********************************************************************


void read_source_potentials(void)

{
  int    i, j, k, j5, ja, jb, jc, ipjp;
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

  /* convert ele.v[] to ele.vrel[] with the relativistic correction */

  ele.vcat = ele.v[cathode.it[1][1]];  /* set cathode potential vcat */
  ipjp = ele.ip*ele.jp;
  for (i = 1; i <= ipjp; ++i)
  ele.vrel[i] = (ele.v[i]-ele.vcat)*(1.0 + param.eps0*(ele.v[i]-ele.vcat));

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


void open_mag_lens_files(void)

{
  if (title.rootm[0] == '\0')
  {
    printf ("\nEnter Magnetic Lens Root Filename:     ");
    gets(title.rootm);
  }

  printf("\nOpening files:\n");

  if (mag.iaxb) 
    mlaxb_file = open_one_file (title.rootm, "axb", "r");
  else
  {
    mldat_file = open_one_file (title.rootm, "dat", "r");
    mlpot_file = open_one_file (title.rootm, "pot", "r");
  }

}


// **********************************************************************
// **********************************************************************


/* set_mag_lens_array_dimensions for setting the array dimensions */
/* from input data file mldat_file                                */

void set_mag_lens_array_dimensions (void)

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

    /* set arrd.jmml = arrd.jmm */

    arrd.jmml = arrd.jmm;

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
    nvalues = read_line (mldat_file, value);  /* read mag.nsym */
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


// **********************************************************************
// **********************************************************************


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

    mag.z    = new_double_vector (0, arrd.ijmml+1);
    mag.r    = new_double_vector (0, arrd.ijmml+1);
    mag.v    = new_double_vector (0, arrd.ijmml+1);

    mag.amap = new_double_vector (0, arrd.ijml*NPTS+1);
    mag.bmap = new_double_vector (0, arrd.ijml*NPTS+1);
    mag.duv  = new_double_vector (0, arrd.ijml*NPDS+1);

    mag.iflag = new_int_vector (0, arrd.ijml+1);
    mag.fflag = new_char_vector (0, arrd.ijml+1);

    meshl.z   = new_double_vector (0, arrd.ijml+1);
    meshl.r   = new_double_vector (0, arrd.ijml+1);
    meshl.rcz = new_double_vector (0, arrd.ijml+1);
    meshl.rcr = new_double_vector (0, arrd.ijml+1);
  }

  /* magnetic arrays used in computing the paraxial motion equation */

  parax.zmag  = new_double_vector (0, arrd.jmml+1);
  parax.vmag  = new_double_vector (0, arrd.jmml+1);
  parax.vrrm  = new_double_vector (0, arrd.jmml+1);
  parax.b     = new_double_vector (0, arrd.jmml+1);
  parax.bz    = new_double_vector (0, arrd.jmml+1);
  parax.bzz   = new_double_vector (0, arrd.jmml+1);

  parax.sb    = new_double_vector (0, arrd.jmml+1);
  parax.sbz   = new_double_vector (0, arrd.jmml+1);
  parax.sbzz  = new_double_vector (0, arrd.jmml+1);

}


// **********************************************************************
// **********************************************************************


void read_magnetic_lens_title(void)

{
  double value[50];

  /* set title.titlee as a blank line */

  title.titlem[0] = ' ';
  title.titlem[1] = '\n';

  /* find a line starting with "title" */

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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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
  int    ncolumn, nrow, ncolumn2, nrow2, i, j, k, l, ipjp0, ipjp;
  int    *m, *n, *m2, *n2;
  double zsym;

  /* allocate arrays m, n, m2, n2 */

  m   = new_int_vector (0, arrd.jmaxl0+1);
  n   = new_int_vector (0, arrd.imaxl+1);
  m2  = new_int_vector (0, arrd.jmaxl0+1);
  n2  = new_int_vector (0, arrd.imaxl+1);

  /* read meshl.z[] = z-coordinates at principal mesh points */

  read_one_table_data(meshl.z,  m,  n,  &ncolumn,  &nrow, mldat_file,
                      arrd.imaxl, arrd.jmaxl0);

  /* read meshl.r[] = r-coordinates at principal mesh points */

  read_one_table_data(meshl.r, m2, n2, &ncolumn2, &nrow2, mldat_file,
                      arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read meshl.rcz[] = radii of curv. in z at principal mesh points */

  read_one_table_data(meshl.rcz, m2, n2, &ncolumn2, &nrow2, mldat_file,
                      arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* read meshl.rcr[] = radii of curv. in r at principal mesh points */

  read_one_table_data(meshl.rcr, m2, n2, &ncolumn2, &nrow2, mldat_file,
                      arrd.imaxl, arrd.jmaxl0);

  check_principal_mesh_numbers (m, n, m2, n2, ncolumn, nrow, ncolumn2, nrow2);

  /* set number of finite elements in z and r directions */

  mag.il  = n[nrow]    - 1;
  mag.jl0 = m[ncolumn] - 1;

  mag.jl  = (mag.nsym == 0) ? mag.jl0 : 2*mag.jl0;

  if (mag.il > arrd.imaxl) error_message ("Too many mesh lines in r direction");
  if (mag.jl > arrd.jmaxl) error_message ("Too many mesh lines in z direction");

  /* set number of mesh points in z and r directions */

  mag.ip  = 2*mag.il  + 1;
  mag.jp0 = 2*mag.jl0 + 1;
  mag.jp  = 2*mag.jl  + 1;

  /* set z and r coordinates for each principal block of the mesh */

  for (j = 2; j <= ncolumn; ++j)
  for (i = 2; i <= nrow;    ++i)
    set_mag_lens_z_and_r_coordinates (m, n, i, j);

  /* compact coordinate values in z[] and r[] */

  compact_coordinate_values (mag.z, mag.ip, mag.jp0, arrd.imml);
  compact_coordinate_values (mag.r, mag.ip, mag.jp0, arrd.imml);

  /* if mag.nsym = 1, set the positive half of z and r coordinates */

  if (mag.nsym == 1)
  {
    ipjp0 = mag.ip*mag.jp0;

    zsym = mag.z[ipjp0];
    for (j = mag.jp0+1; j <= mag.jp; ++j)
    for (i = 1; i <= mag.ip; ++i)
    {
      k = (j-1)*mag.ip + i;
      l = (2*mag.jp0-j-1)*mag.ip + i;
      mag.z[k] = 2.0*zsym - mag.z[l];
      mag.r[k] = mag.r[l];
    }
  }

  /* set r coordinates at the axis exactly to zero */

  ipjp  = mag.ip*mag.jp;
  for (i = mag.ip; i <= ipjp; i += mag.ip)  mag.r[i] = 0.0;

  /* add the shift of magnetic lens mag.zml into z coordinates */

  for (i = 1; i <= ipjp; ++i) mag.z[i] += mag.zml;

  delete_int_vector (m, 0);
  delete_int_vector (n, 0);
  delete_int_vector (m2, 0);
  delete_int_vector (n2, 0);

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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
      (ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0);

    /* if mag.nsym = 1, set iflag for the elements on the positive half plane */

    if (mag.nsym == 1)
    {
      jax = 2*(mag.jl0+1) - jb;
      jbx = 2*(mag.jl0+1) - ja;
      
      set_flags_inside_or_adjacent_to_material
        (jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0);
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
          (ja, jb, ia, ib, mag.il, mag.jl, mag.iflag, 0);

        if (mag.nsym == 1)
        {
          jax = 2*(mag.jl0+1) - jb;
          jbx = 2*(mag.jl0+1) - ja;

          set_flags_inside_or_adjacent_to_material
            (jax, jbx, ia, ib, mag.il, mag.jl, mag.iflag, 0);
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


// **********************************************************************
// **********************************************************************


void read_magnetic_potentials(void)

{
  int    i, j, k, l, j5, ja, jb, jc, ipjp, ipjp0;
  double value[50], factor, vc, pi2;

  /* skip over four lines on mlpot_file */

  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);
  read_line (mlpot_file, value);

  /* set j5 = first integer equal to or greater than mag.jp  */
  /*          which is an exact multiple of 5                 */

  j5 = ((mag.jp0+4)/5)*5;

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

  ipjp  = mag.ip*mag.jp;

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


// **********************************************************************
// **********************************************************************
  

void initialise_variables(void)

{
  int    i, iljl;
  double zsmax, zmmax;

  /* initialise magnetic flags to '0' */

  if (param.m == 1 && mag.iaxb == 0)
  {
    iljl = mag.il*mag.jl;
    for (i = 1; i <= iljl; ++i) mag.fflag[i] = '0';
  }

  /* set ray.zexit = position of the exit plane */

  if (ele.jelax > 0)  ray.zexit = ele.z[(2*ele.jelax-1)*ele.ip];
  else
  {
    zsmax = ele.z[ele.ip*ele.jp];
    zmmax = (param.m == 1 && mag.iaxb == 0) ? mag.z[mag.ip*mag.jp] : -1.e7;
    ray.zexit = (zsmax > zmmax)  ? zsmax : zmmax;
  }

  ray.t0    = 0.0;
  ray.recl   = 2*sizeof(double);
  ray.itstep = 0;

}


// **********************************************************************
// **********************************************************************


void set_source_and_ml_mapping_coefficients(void)

{

  /* set mapping coefficients array for electron source */

  set_mapping_coefficients_array
    (ele.z, ele.r, ele.amap, ele.bmap, ele.il, ele.jl);

  /* if param.m = 1, set mapping coefficients array for mag lens */

  if (param.m == 1 && mag.iaxb == 0) set_mapping_coefficients_array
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
      amap[l+2] = 0.5 *(-z2+z8);
      amap[l+3] = 0.5 *( z4-z6);
      amap[l+4] = 0.25*(-z1+z3+z7-z9);
      amap[l+5] = 0.5 *( z8-z5-z5+z2);
      amap[l+6] = 0.5 *( z4-z5-z5+z6);
      amap[l+7] = 0.25*( z1-z3-z4-z4+z6+z6+z7-z9);
      amap[l+8] = 0.25*(-z1+z2+z2-z3+z7-z8-z8+z9);
      amap[l+9] = 0.25*( z1-z2-z2+z3-z4-z4+4.0*z5-z6-z6+z7-z8-z8+z9);

      bmap[l+1] = r5;
      bmap[l+2] = 0.5 *(-r2+r8);
      bmap[l+3] = 0.5 *( r4-r6);
      bmap[l+4] = 0.25*(-r1+r3+r7-r9);
      bmap[l+5] = 0.5 *( r8-r5-r5+r2);
      bmap[l+6] = 0.5 *( r4-r5-r5+r6);
      bmap[l+7] = 0.25*( r1-r3-r4-r4+r6+r6+r7-r9);
      bmap[l+8] = 0.25*(-r1+r2+r2-r3+r7-r8-r8+r9);
      bmap[l+9] = 0.25*( r1-r2-r2+r3-r4-r4+4.0*r5-r6-r6+r7-r8-r8+r9);
      l += (int)NPTS;
    }
  }

}


// **********************************************************************
// **********************************************************************


void set_mapping_coefficients_for_one_element
     (double amap[], double bmap[], int i, int j, int il)

{
  int k;

  k = 9 * ((j-1)*(il+1)+i-1)+1;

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


// **********************************************************************
// **********************************************************************


  /* Step 2 - Compute the Trajectories in Source */


void compute_trajectories_in_source(void)

{
  printf("\nStep 2 - Computing Trajectories\n\n");

  evaluate_range_of_emission_area();

  if (ray.icutoff != 1)
  {
    set_number_of_trajectories_needed();

    compute_cathode_current_densities();

    compute_trajectories_by_rk_method();
  }

}


// **********************************************************************
// **********************************************************************


void evaluate_range_of_emission_area(void)

{

  set_cumulative_lengths_on_cathode();
  set_cathode_fields(ele.v, cathode.ec, cathode.vc);
  compute_current_densities_on_cathode(cathode.ec, cathode.vc);

}


// **********************************************************************
// **********************************************************************


void set_cumulative_lengths_on_cathode(void)

{
  int    i, ip1, ic0, ic, k;
  double darc, rc0, za0, zb0, ra0, rb0, wid, warc, factor;
  double rk, zm, rm, dz, dr, dl, d0, signrc, z0, r0, alpha, alphaa, alphab;

  /* initialise some parameters */

  ip1  = ele.ip - 1;
  ic0  = ip1*cathode.kt;
  ic   = ic0;

  warc = 0.0;
  cathode.arc[ic0+1] = 0.0;
  cathode.sis[ic0+1] = 0.0;

  /* loops for each small element along the cathode surface */

  /* calculate area for each small element */

  for (i = ip1; i >= 1; --i)
  {
    rc0 = cathode.rcc[i];
    za0 = ele.z[i+1];
    zb0 = ele.z[i];
    ra0 = ele.r[i+1];
    rb0 = ele.r[i];
    wid = calculate_line_length(za0, ra0, zb0, rb0)/(double)cathode.kt;

    for (k = 1; k <= cathode.kt; ++k)
    {
      /* set rk = radial coordinate at centre of small element */

      factor = ((double)k-0.5)/(double)cathode.kt;

      if (rc0 == 0.0)
        rk = ra0 + factor*(rb0-ra0);
      else
      {
        zm = 0.5*(za0+zb0);
        rm = 0.5*(ra0+rb0);
        dz = zb0 - zm;
        dr = rb0 - rm;
        dl = sqrt(dz*dz+dr*dr);
        d0 = rc0*rc0 - dl*dl;
        if (d0 < 0.0)  error_message ("Cathode radius of curvature too small");
        else  d0 = sqrt(d0);
        signrc = (rc0 > 0.0)  ? 1.0  : -1.0;
        z0 = zm - d0*dr*signrc/dl;
        r0 = rm + d0*dz*signrc/dl;

        alphaa = atan2(fabs(ra0-r0), fabs(za0-z0));
        alphab = atan2(fabs(rb0-r0), fabs(zb0-z0));

        if (fabs(alphab-alphaa) > constant.pi)
        {
          if (alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        rk    = r0 + rc0*signrc*sin(alpha);
      }

      /* calculate area of each element */

      cathode.si[ic]  = (param.sym) ? 2.*constant.pi*rk*wid : wid;
      cathode.sis[ic] = cathode.sis[ic+1] + cathode.si[ic];

      /* calculate cumulative arc length */

      warc += wid;
      cathode.arc[ic] = warc;

      --ic;
    }
  }

  /* set ray.sem[] = cumulative lengths for each mesh line along cathode */

  ray.sem[ele.ip] = 0.0;
  for (i = ip1; i >= 1; --i)
  {
    k   = i*cathode.kt;
    darc = cathode.kt*(cathode.arc[k-1]-cathode.arc[k]);
    ray.sem[i] = ray.sem[i+1] + darc;
  }

}


// **********************************************************************
// **********************************************************************


double calculate_line_length (double x1, double y1, double x2, double y2)

{
  double length, dx, dy;

  dx = x2 - x1;
  dy = y2 - y1;
  length = sqrt (dx*dx + dy*dy);

  return length;

}


// **********************************************************************
// **********************************************************************


/* set_cathode_fields for setting the electrostatic fields on the cathode */
/* using the potentials on the second mesh line in front of the cathode   */


void set_cathode_fields(double v[], double ec[], double vc[])

{
  int    ip1, ic0, ic, idiode, i, i1, k;
  double rc0, rci, za0, zb0, ra0, rb0, za1, zb1, ra1, rb1, va1, vb1, h0;
  double z01, r01, z0n, r0n, zm, rm, dz, dr, dl, d0, signrc, z0, r0,
         alphaa, alphab, alpha, factor;
  double h1x, h2x, v1x, v2x, h, vax;

  /* loop for each semi-element on the cathode */

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic  = ic0;
  idiode = (param.sym) ? ele.ip + ele.ip : ele.ip;

  for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
  {
    rc0 = cathode.rcc[i];

    /* set coordinates and potentials for the i-th semi-element */

    za0 = ele.z[i+1];
    zb0 = ele.z[i];
    ra0 = ele.r[i+1];
    rb0 = ele.r[i];

    i1  = i + idiode;
    za1 = ele.z[i1+1];
    zb1 = ele.z[i1];
    ra1 = ele.r[i1+1];
    rb1 = ele.r[i1];

    va1 = ele.v[i1+1] - ele.vcat;
    vb1 = ele.v[i1] - ele.vcat;

    /* if rc0 > 0, set rci = radius of curvature for the mesh line */
    /* in front of cathode                                         */

    if (rc0 != 0.0)
    {
      zm = 0.5*(za0+zb0);
      rm = 0.5*(ra0+rb0);
      dz = zb0 - zm;
      dr = rb0 - rm;
      dl = sqrt(dz*dz+dr*dr);
      d0 = rc0*rc0-dl*dl;
      if (d0 < 0.0)  error_message ("Cathode radius of culvature too small");
      else  d0 = sqrt(d0);
      signrc = (rc0 > 0.0)  ? 1.0 : -1.0;

      z0 = zm - d0*dr*signrc/dl;
      r0 = rm + d0*dz*signrc/dl;

      rci = 0.5*signrc*(calculate_line_length(z0, r0, za1, ra1)
          +             calculate_line_length(z0, r0, zb1, rb1));
    }

    /* loop for each small diode in semi-element */

    for (k = 1; k <= cathode.kt; ++k)
    {
      factor = ((double)k-0.5)/(double)cathode.kt;

      /* define the position of the small diode using two ways           */
      /* (1) define a planar diode as a part of semi-element             */
      /* (2) define a planar diode using a line normal to the cahtode    */
      /* if the mesh element adjacent to the cathode has a normal shape, */
      /* these two methods give the same results                         */

      /* first method */

      /* straight section */

      if (rc0 == 0.0)
      {
        /* for z01, r01 on the cathode */

        z01 = za0 + factor*(zb0-za0);
        r01 = ra0 + factor*(rb0-ra0);

        /* for z0n, r0n on the anode */

        z0n = za1 + factor*(zb1-za1);
        r0n = ra1 + factor*(rb1-ra1);
      }

      /* spherical arc section */

      else
      {
        /* for z01, r01 on the cathode */

//xz        z0 = zm - d0*dr*signrc/dl;
//xz        r0 = rm + d0*dz*signrc/dl;

        alphaa = arctan2(ra0-r0, za0-z0);
        alphab = arctan2(rb0-r0, zb0-z0);

        if (fabs(alphab-alphaa) >= constant.pi)
        {
          if (alphaa < alphab)  alphaa += 2.*constant.pi;
          else alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        z01   = z0 + rc0*signrc*cos(alpha);
        r01   = r0 + rc0*signrc*sin(alpha);

        /* for z0n, r0n on the anode */

        alphaa = arctan2(ra1-r0, za1-z0);
        alphab = arctan2(rb1-r0, zb1-z0);

        if (fabs(alphab-alphaa) > constant.pi)
        {
          if (alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha  = alphaa + factor*(alphab-alphaa);
        z0n    = z0 + rci*signrc*cos(alpha);
        r0n    = r0 + rci*signrc*sin(alpha);
      }

      h1x    = calculate_line_length(z01, r01, z0n, r0n);
      v1x    = va1 + factor*(vb1-va1);

      /* second method */

      /* set (z01, r01) and (z0n, r0n) as the coordinates for two points */
      /* on the line normal to the cathode                               */

      /* straight line section */

      if (rc0 == 0.0)
      {
        z01 = za0 + factor*(zb0-za0);
        r01 = ra0 + factor*(rb0-ra0);

        dz  = zb0 - za0;
        dr  = rb0 - ra0;
        dl  = sqrt(dz*dz+dr*dr);
        h0  = calculate_line_length(za0, ra0, zb0, zb1);
        z0n = z01 + h0*dr/dl;
        r0n = r01 - h0*dz/dl;
      }

      /* spherical arc section */

      else
      {

        alphaa = arctan2(ra0-r0, za0-z0);
        alphab = arctan2(rb0-r0, zb0-z0);

        if (fabs(alphab-alphaa) > constant.pi)
        {
          if (alphaa < alphab)  alphaa += 2.*constant.pi;
          else  alphab += 2.*constant.pi;
        }

        alpha = alphaa + factor*(alphab-alphaa);
        z01   = z0 + rc0*signrc*cos(alpha);
        r01   = r0 + rc0*signrc*sin(alpha);

        z0n   = z0 + rci*signrc*cos(alpha);
        r0n   = r0 + rci*signrc*sin(alpha);
      }

      set_intersection_between_mesh_and_normal_line
        (&h2x, &v2x, z01, r01, z0n, r0n, v, idiode);
      if (rc0 > 0.0) h2x = calculate_line_length(z01, r01, z0n, r0n);

      /* compare h1x and h2x from these two computations */
      /* choose the value for the smaller h              */

      if (h2x < h1x)
      {
        h   = h2x;
        vax = v2x;
      }
      else
      {
        h   = h1x;
        vax = v1x;
      }

      vc[ic] = vax;
      ec[ic] = (param.sym && rc0 > 0.0) ? vax*(rc0+h)/(rc0*h) : vax/h;
      cathode.hc[ic] = h;
      
      --ic;
    }
  }

}


// **********************************************************************
// **********************************************************************


void set_intersection_between_mesh_and_normal_line
     (double *hx, double *vx, double x1, double y1,
      double x2, double y2, double v[], int imesh)

{
  int    i, i1;
  double x3, y3, x4, y4, xc, yc, h3c, h4c;

  /* loop along the mesh column */

  for (i = 1; i < ele.ip; ++i)
  {
    i1 = i + imesh;
    x3 = ele.z[i1];
    y3 = ele.r[i1];
    x4 = ele.z[i1+1];
    y4 = ele.r[i1+1];
    set_intersection_coordinates_between_two_lines
      (&xc, &yc, x1, y1, x2, y2, x3, y3, x4, y4);

    if ((x3-xc)*(x4-xc) <= 0.0 && (y3-yc)*(y4-yc) <= 0.0)
    {
      *hx = sqrt((x1-xc)*(x1-xc)+(y1-yc)*(y1-yc));
      h3c = sqrt((x3-xc)*(x3-xc)+(y3-yc)*(y3-yc));
      h4c = sqrt((x4-xc)*(x4-xc)+(y4-yc)*(y4-yc));
      *vx = v[i1] + (v[i1+1]-v[i1])*h3c/(h3c+h4c) - ele.vcat;
      break;
    }
  }

}


// **********************************************************************
// **********************************************************************


/* set_intersection_coordinates_between_two_lines for setting intersection */
/* coordinates (xc, yc) between two straight lines (x1, y1, x2, y2) and    */
/* (x3, y3, x4, y4)                                                        */


void set_intersection_coordinates_between_two_lines
     (double *xc, double *yc, double x1, double y1, double x2,
      double y2, double x3, double y3, double x4, double y4)

{
  double a, b;

  /* special cases when x1 == x2, y1 == y2, x3 == x4 and y3 == y4 */

  if (x1 == x2)
  {
    *xc = x1;
    if (x3 != x4)  *yc = y3 + (y4-y3)*(*xc-x3)/(x4-x3);
    else *yc = (x1 == x3) ? y3 : 1.e6;
  }
  else
  if (y1 == y2)
  {
    *yc = y1;
    *xc = (y3 == y4) ? 1.e6 : x3 + (x4-x3)*(*yc-y3)/(y4-y3);
    if (y3 != y4)  *xc = x3 + (x4-x3)*(*yc-y3)/(y4-y3);
    else *xc = (y1 == y3) ? x3 : 1.e6;
  }
  else
  if (x3 == x4)
  {
    *xc = x3;
    *yc = y1 + (y2-y1)*(*xc-x1)/(x2-x1);
  }
  else
  if (y3 == y4)
  {
    *yc = y3;
    *xc = x1 + (x2-x1)*(*yc-y1)/(y2-y1);
  }

  /* general case */

  else
  {
    a   = (x2-x1)/(y2-y1);
    b   = (x4-x3)/(y4-y3);
    if (fabs(a-b) > 1.e-10)
    {
      *yc = (x3-x1+a*y1-b*y3)/(a-b);
      *xc = x1 + a*(*yc-y1);
    }
    else  *xc = *yc = 1.e6;
  }
    
}


// **********************************************************************
// **********************************************************************


void compute_current_densities_on_cathode(double ec[], double vc[])

{
  int    ip1, ic0, ic, i, k;
  double cur;

  /* initialise some parameters */

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic  = ic0;
  cur = 0.0;

  for (i = 1; i <= ic0; ++i)
  {
    cathode.cj[i]  = 0.0;
    cathode.ci[i]  = 0.0;
  }

  /* loops for each small element along the cathode surface             */
  /* calculate current density cj and current ci for each small element */

  for (i = ip1; i >= cathode.it[cathode.num][1]; --i)
  {

    for (k = 1; k <= cathode.kt; ++k)
    {
      cathode.cj[ic] = calculate_cathode_current_density(ec[ic], vc[ic], i, ic);
      cur += cathode.cj[ic]*cathode.si[ic];
      cathode.ci[ic] = cur;

      --ic;
    }
  }

  /* set the emission edge */

  set_emission_edge(param.pedge);

}


// **********************************************************************
// **********************************************************************


double calculate_cathode_current_density(double ec, double vc, int i, int l)

{
  double cjc, cj1, cj2, cj3, cjm, cj0;
  double hem, lambda, d0, d, ad2, y, v, t, b, p, sp, dphi, c, q, sq,
         ec0, vce, vwe, cf;
  int    n, icat;

  /* if vc <= 0, no emission current density */

  if (vc <= 0.0) cjc = 0.0;

  /* if vc > 0, calculate cathode current density */

  else
  {

    /* set icat signifying which sector of cathode the computing point is at */

    icat = -1;
    for (n = 1; n <= cathode.num; ++n)
      if (i >= cathode.it[n][1] && i < cathode.it[n][2])  icat = n;

    if (icat < 0)
    {
      cjc             = 0.0;
      cathode.type[l] = 'N';
    }
    else
    {

      /* for electron emission calculate cathode current density    */
      /* using the following three formulae and set the maximum     */
      /* value cjm as the maximum permitted cathode current density */

      if (param.electron == 'y')
      {

        /* when cjab > 0.0, set cjm = cjab */

        if (cathode.cjab[icat] > 0.0)
        {
          cjm = cathode.cjab[icat];
          cathode.type[l] = 'R';
        }
 
        /* else calculate the cathode current density with three formulae */

        else
        {
          /* cj1 - Richardson-Dushman formula */

          cj1 = cathode.a[icat]*cathode.tc[icat]*cathode.tc[icat]
            * exp(-11608.7*cathode.w[icat]/cathode.tc[icat])
            * exp(0.4403*sqrt(ec)/cathode.tc[icat]);

          /* cj2 - Fowler-Nordheim formula */

          if (ec < 1.e8)  cj2 = 0.0;
          else
          {
            hem    = constant.h/sqrt(2.0*constant.e*constant.m);
            lambda = hem/sqrt(cathode.w[icat]);
            d0     = 0.25*constant.e*ec/constant.pi;
            d      = d0*lambda;
            ad2    = cathode.a[icat]*d*d/(constant.k*constant.k);
            y      = sqrt(d0/constant.e0)/cathode.w[icat];
            v      = 1.0 - pow(y,1.69);
            t      = 1.0 + 0.1107*pow(y,1.33);
            b      = 2.0*v/(3.0*t);
            cj2    = ad2*exp(-b*constant.e*cathode.w[icat]/d);
          
            /* set the temperature correction coefficient sp */

            p      = constant.k*cathode.tc[icat]/d;
            if (p < 1.e-3)   sp = 1.0;
            else if (p <= 0.7)  sp = constant.pi*p/sin(constant.pi*p);
                 else           sp = 0.7*constant.pi/sin(0.7*constant.pi);

            cj2 *= sp;
          }

          /* cj3 - Extended Schottky formula */

          if (ec <= 0.0)  cj3 = 0.0;
          else
          {
            dphi = sqrt(0.25*constant.e*ec/(constant.pi*constant.e0));
            c    = constant.h*ec*sqrt(constant.e)/(2.*constant.pi*constant.pi
                 * sqrt(constant.m*dphi));
            q    = c/(constant.k*cathode.tc[icat]);

            if (q < 1.e-3)  sq = 1.0;
            else if (q <= 0.7)  sq = constant.pi*q/sin(constant.pi*q);
                 else           sq = 0.7*constant.pi/sin(0.7*constant.pi);

            cj3 = cj1*sq;
          }

          /* set cjm = max(cj1,cj2,cj3) maximum permitted cathode current density */

          if (cj1 > cj2 && cj1 > cj3)
          {
            cjm   = cj1;

            /* set type = 'R' for Richardson-Dushman formula */

            cathode.type[l] = 'R';
          }
          else  if (cj2 > cj3)
          {
            cjm   = cj2;

            /* set type = 'F' for field emission formula */

            cathode.type[l] = 'F';
          }
          else
          {
            cjm   = cj3;

            /* set type = 'R' for Richardson-Dushman formula */

            if (sq < 1.05)   cathode.type[l] = 'R';

            /* set type = 'E' for the extended Schottky formula */

            else           cathode.type[l] = 'E';
          }
        }
      }

      /* for gas ion emission using the ionisation formula */

      else if (param.gion == 'y')
      {
        b     = 4.6e7;
        c     = 7.6e-4;
        ec0   = 0.01 * ec;
        vce   = param.vion - c*sqrt(ec0);
        if (vce < 0.0)  error_message("Wrong gas ion emission coefficients");
        else  vce = sqrt(vce);
        vwe   = (param.vion - cathode.w[icat])/ec0;
        cjm   = 1.e4*param.aion * exp(-b*sqrt(vce)*vwe);

        /* set type = 'I' for gas ion emission */

        cathode.type[l] = 'I';
      }

      /* for liquid metal ion emission using field-evaporation model */

      if (param.lmis == 'y')
      {
        if (ec >= 0.0)
        {
          cf = sqrt(constant.e/(4.*constant.pi*constant.e0));
          q    = lmis.h + param.eion*lmis.vi - lmis.w - cf*sqrt(ec);
          if (q < 0.0) q = 0.0;
          cjm  = lmis.coef*exp(-constant.e*q/(constant.k*lmis.t));
        }
        else cjm = 0.0;

        /* set type = 'L' for LMIS */

        cathode.type[l] = 'L';
      }

      /* calculate the space charge limited cathode current density cj0   */
      /* using the Child's law j = 4*e0*sqrt(2*eta)*vc*sqrt(vc)/(9*hc*hc) */

      cj0 = 4.0*constant.e0*sqrt(2.0*param.eta)*vc*sqrt(vc)
          / (9.0*cathode.hc[l]*cathode.hc[l]);

      /* set the actual cathode current density cjc = min(cj0, cjm) */
      /* set flag kst = 1 for space charge limited case             */

      cjc  = (cj0 < cjm) ? cj0 : cjm;
      if (cj0 < cjm)
      {
        /* set type = 'S' for space charge limited case */

        cathode.type[l] = 'S';
      }
    }
  }

  return cjc;

}


// **********************************************************************
// **********************************************************************


void set_emission_edge(double pedge)

{
  int    ip1, ic0, ic1, i, k, l;
  int    kc = 0;
  double cur;

  ip1 = ele.ip - 1;
  ic0 = ip1*cathode.kt;
  ic1 = (cathode.it[cathode.num][1]-1)*cathode.kt + 1; /* overall current */
  cur = cathode.ci[ic1];

  ray.icutoff = 0;

  /* if cur = 0 (gun is cut-off), set cathode.ic0 = ic0 and ray.icutoff = 1 */

  if (cur == 0.0)
  {
    cathode.ic0 = ic0;
    cathode.cur = 0.0;
    ray.icutoff = 1;
  }

  /* set edge of emission containing portion (pedge) of total current */

  else
  {
    l = ic0;
    for ( i = ip1; i >= cathode.it[cathode.num][1]; --i)
    {
      for (k = 1; k <= cathode.kt; ++k)
      {
        if (cathode.ci[l] >= pedge*cur)
        {
          ray.ic0     = i;
          cathode.ic0 = l;
          cathode.cur = cathode.ci[l];

          kc = 1;
          break;
        }
        --l;
      }
      if (kc) break;
    }
  }

}


// **********************************************************************
// **********************************************************************


void set_interval_between_two_rays(int lti)

{
  int    iabp;
  double sem1, sem2;

  /* set ray.lti1  = number of rays in the emission region (1)              */
  /*     ray.dsem1 = width of ray tube in the emission region (1)           */
  /*     ray.lti2  = number of rays in the emission region (2)              */
  /*     ray.dsem2 = width of ray tube in the emission region (2)           */
  /* the rays emitted from region (1) will contribute to ab computaion      */
  /* the rays emitted from region (2) will not contribute to ab computation */

  iabp = ray.iab + ray.iab - 1;

  if (ray.ic0 < iabp)  /* there are two emission regions */
  {
    sem1 = ray.sem[iabp];                   /* cathode length for region (1) */
    sem2 = cathode.arc[cathode.ic0] - sem1; /* cathode length for region (2) */
    ray.lti1  = (sem2 > sem1) ? lti/2 + 1
              : (int)((double)lti*sem1/cathode.arc[cathode.ic0]);
    ray.lti2  = lti - ray.lti1;
    ray.dsem1 = sem1/(double)ray.lti1;
    ray.dsem2 = sem2/(double)ray.lti2;
  }
  else     /* there is only one region */
  {
    ray.lti1  = lti;
    ray.lti2  = 0;
    ray.dsem1 = cathode.arc[cathode.ic0]/(double)lti;
    ray.dsem2 = ray.dsem1;
  }

}


// **********************************************************************
// **********************************************************************


void set_number_of_trajectories_needed(void)

{
  int itraj, ica, lca;

  arrd.lmax = param.ltm;

  do
  {

    allocate_trajectory_memory_1();

    ray.lti   = arrd.lmax;

    set_interval_between_two_rays(ray.lti);

    set_initial_conditions_for_trajectories(ray.lti, 0);

    initialise_raytrace_values();

    ray.iexit = 0;
    ray.jexit = 0;
    ray.kexit = 0;
    ray.lexit = 0;
    for (itraj = 1; itraj <= ray.lti; ++itraj)
    {
      compute_trajectory_by_ps_method(itraj);
      if (ray.kexit || ray.jexit) break;
    }

    ica = (ele.ip - ray.ic0)/2;
    lca = (ele.ip-1-ica)*cathode.kt;
    if (ray.lexit <= 2 || ray.kexit)
    {
      if (ica >= 1)
      {
        ray.ic0    += ica;
        cathode.ic0 = lca;
      }
      else arrd.lmax += param.ltm;
    }
    else
    {
      ray.lti *= param.ltm/ray.lexit;
      arrd.lmax = ray.lti;
      allocate_trajectory_memory_2(param.ltm);
      set_interval_between_two_rays(ray.lti);
      break;
    }
    free_trajectory_memory_1();
  }
  while (1);
    
}


// **********************************************************************
// **********************************************************************


void allocate_trajectory_memory_1 (void)

{
  /* arrays related to the trajectories */

  ray.zint  = new_double_vector (0, arrd.lmax+1);
  ray.rint  = new_double_vector (0, arrd.lmax+1);
  ray.sint  = new_double_vector (0, arrd.lmax+1);

}


// **********************************************************************
// **********************************************************************


void allocate_trajectory_memory_2(int lmax)

{
  /* arrays related to the trajectories */

  ray.zint  = new_double_vector (0, lmax+1);
  ray.rint  = new_double_vector (0, lmax+1);
  ray.sint  = new_double_vector (0, lmax+1);

  ray.zct   = new_double_vector (0, lmax+1);
  ray.rct   = new_double_vector (0, lmax+1);
  ray.rexit = new_double_vector (0, lmax+1);
  ray.sexit = new_double_vector (0, lmax+1);

  ray.ci    = new_double_vector (0, lmax+1);
  ray.cj    = new_double_vector (0, lmax+1);
  ray.temi  = new_char_vector (0, lmax+1);

}


// **********************************************************************
// **********************************************************************


void free_trajectory_memory_1(void)

{
  /* arrays related to the trajectories */

  delete_double_vector (ray.zint, 0);
  delete_double_vector (ray.rint, 0);
  delete_double_vector (ray.sint, 0);

}


// **********************************************************************
// **********************************************************************


/* set_initial_conditions_for_trajectories for setting the initial positions */
/* slopes and energies for the trajectories                                  */


void set_initial_conditions_for_trajectories(int lti, int kk)

{
  int    i, l, ip1, ip2;
  double h0, uint, stc, seml, dsem0, rc0, za0, ra0, zb0, rb0, zba0, rba0,
         factor, dz, dr, dl, zm, rm, d0, z0, r0,
         alphaa, alphab, alpha, signrc, eps;

  /* set some constants */

  ip1  = ele.ip - 1;
  ip2  = ele.ip + ele.ip;
  h0   = ele.z[ip2] - ele.z[ele.ip];

  /* set distance stc between initial positions of trajectories and cathode */

  uint = 0.1;
  stc = uint*h0;

  /* loop for each semi-element along the cathode from the axis */

  l = 0;
  seml = ray.dsem1;
  eps  = 1.e-4*seml;

  for (i = ip1; i >= ray.ic0; --i)
  {
    rc0 = cathode.rcc[i];  /* cathode radius of curvature */

    /* set z and r coordinates for the mesh points on the cathode */

    za0 = ele.z[i+1];
    ra0 = ele.r[i+1];
    zb0 = ele.z[i];
    rb0 = ele.r[i];

  /* check if the trajectory is inside the i-th semi-element */

    do
    {
      if (seml > ray.sem[i]+eps)  break;
      else
      {
        ++l;  /* increment l */
        if (l > lti) break;
  
        /* find the initial position of trajectory normal to the cathode */
        /* with a distance of stc                                        */

        factor = (seml - ray.sem[i+1])/(ray.sem[i] - ray.sem[i+1]);
        if (rc0 == 0.0)  /* for flat cathode */
        {
          zba0 = za0 + factor*(zb0-za0);
          rba0 = ra0 + factor*(rb0-ra0);
          dz   = zb0 - za0;
          dr   = rb0 - ra0;
          dl   = sqrt(dz*dz + dr*dr);
          if (kk)
          {
            ray.zct[l]  = zba0;    /* initial z coordinate on cathode */
            ray.rct[l]  = rba0;    /* initial r coordinate on cathode */
          }
          ray.zint[l] = zba0 + stc*dr/dl; /* initial z coordinate */
          ray.rint[l] = rba0 - stc*dz/dl; /* initial r coordinate */
          ray.sint[l] = -dz/dl;           /* sine value of initial angle */
        }
        else             /* for spherical cathode */
        {
          zm = 0.5 * (za0+zb0);
          rm = 0.5 * (ra0+rb0);
          dz = zb0 - zm;
          dr = rb0 - rm;
          dl = sqrt(dz*dz + dr*dr);
          d0 = rc0*rc0 -dl*dl;
          if (d0 < 0.0)  error_message ("Cathode radius of curvature too small");
          else  d0 = sqrt(d0);
          signrc = (rc0 < 0.0) ? -1.0 : 1.0;
          z0 = zm - signrc*d0*dr/dl;  /* z coordinate of centre of curvature */
          r0 = rm + signrc*d0*dz/dl;  /* r coordinate of centre of curvature */
          alphaa = arctan2(ra0-r0, za0-z0);
          alphab = arctan2(rb0-r0, zb0-z0);

          if (fabs(alphab-alphaa) >= constant.pi)
          {
            if (alphaa < alphab)  alphaa += 2.0*constant.pi;
            else  alphab += 2.0*constant.pi;
          }

          if (fabs(alphab-alphaa) >= constant.pi)
            error_message ("in computing alphaa or alphab");

          alpha  = alphaa + factor*(alphab-alphaa);

          if (kk)
          {
            ray.zct[l]  = z0 + signrc*rc0*cos(alpha);
            ray.rct[l]  = r0 + signrc*rc0*sin(alpha);
          }
          ray.zint[l] = z0 + signrc*(rc0+stc)*cos(alpha);
          ray.rint[l] = r0 + signrc*(rc0+stc)*sin(alpha);
          ray.sint[l] = signrc*sin(alpha);
        }
      }

      /* increment seml */

      dsem0 = (l < ray.lti1) ? ray.dsem1 : ray.dsem2;
      if (l < lti)   seml += dsem0;
      else break;
    }
    while (1);
  }

}


// **********************************************************************
// **********************************************************************


/* initialise_raytrace_values for initialising some relevant values */
/* used in ray tracing                                              */


void initialise_raytrace_values(void)

{
  int i, iljl;

  /* initialise flag array ele.fflag to zero */

  iljl = ele.il * ele.jl;
  for (i = 1; i <= iljl; ++i)  ele.fflag[i]='0';

}


// **********************************************************************
// **********************************************************************


void compute_trajectory_by_ps_method(int itraj)

{

  set_initial_velocity_of_trajectory(itraj); /* set initial velocity */

  /* if potential is negative, abandon this trajectory */

  if (ele.vi < 0.0) return;

  compute_one_trajectory_by_ps_method(0.0);

  if (ray.iexit == 0 && itraj == 1)  ray.kexit = 1;

  if (ray.iexit == 1) ray.lexit = itraj;

  if (ray.iexit == 0 && itraj > 1) ray.jexit = 1;

}


// **********************************************************************
// **********************************************************************


void set_initial_velocity_of_trajectory(int itraj)

{
  int    i, j;
  int    imeshe = 0;
  double vdot;

  /* set coordinates zq and rq of initial trajectory */

  ray.zq  = ray.zint[itraj];
  ray.rq  = ray.rint[itraj];
  ray.xq  = ray.rq;
  ray.yq  = 0.0;
  ray.thq = 0.0;

  /* set initial velocity components */

  for (j = 1; j <= 2; ++j)
  {
    for (i = ele.il; i >= 1; --i)
    {
      imeshe = compute_field_components
               (ele.vrel, ele.duv, ele.amap, ele.bmap, ele.iflag, ele.fflag,
                &ele.sl, &ele.uq, &ele.vq, i, j, ele.il, 1.0);

      if (imeshe)
      {
        ele.iq = i;
        ele.jq = j;
        break;
      }
    }
    if (imeshe) break;
  }
  if (imeshe != 1) error_message ("Wrong initial trajectory conditions");

  /* if potential is negative, abandon this trajectory */

  if (ele.vi < 0.0) return;

  vdot = (ele.vi < 0.0) ? 0.0 : sqrt(2.0*param.eta*ele.vi);
  ray.zdotq = vdot*sqrt(1.0-ray.sint[itraj]*ray.sint[itraj]);
  ray.xdotq = vdot*ray.sint[itraj];
  ray.ydotq = 0.0;

  /* initialise ray.iexit, ray.iouter, mag.iq and mag.jq */

  ray.iexit  = 0;
  ray.iouter = 0;
  if (param.m)
  {
    mag.iq     = mag.il;
    mag.jq     = 1;
  }

}
 

// **********************************************************************
// **********************************************************************


/* compute_one_trajectory_by_ps_method for computing a trajectory */
/* from the initial position till the exit plane                  */


void compute_one_trajectory_by_ps_method(double veli)

{
  do
  {
    compute_electrostatic_and_magnetic_fields(veli);

    if (ray.ihit == 1) break;
    if (ele.iele == 0 && mag.imag == 0)
    {
      if (param.m == 0)
      {
        if (ele.jq >= ele.jl) ray.iexit  = 1;
        if (ele.iq <= 1)      ray.iouter = 1;
      }
      else
      {
        if (ele.jq >= ele.jl && mag.jq >= mag.jl) ray.iexit  = 1;
        if (ele.iq <= 1 && mag.iq <= 1)           ray.iouter = 1;
      }
      break;
    }

    compute_next_step_of_trajectory_by_ps_method();

    if (ray.iexit == 1 || ray.iouter == 1)  break;

  }
  while(1);

}


// **********************************************************************
// **********************************************************************


void compute_cathode_current_densities(void)

{
  int    i, k, l, ip1, k0;
  double *ci, *si;
  double factori, seml, arc0, eps;

  ci = new_double_vector (0, param.ltm+1);
  si = new_double_vector (0, param.ltm+1);

  l    = 0;                         /* initialise ray number */
  seml = ray.dsem1;                 /* initialise cumulative length for upper point */
  arc0 = cathode.arc[cathode.ic0];  /* maximum arc length on cathode */
  eps  = 0.001*seml;                /* small value */
  ci[0] = 0.0;
  si[0] = 0.0;

  /* loop for each semi-element along the cathode from the axis */

  ip1 = ele.ip - 1;
  for (i = ip1; i >= ray.ic0; --i)
  {

    /* check if the ray position is inside the ith semi-element */

    do
    {
      if (seml > ray.sem[i]+eps)  break;
      else
      {

        /* set current and current density for ray tube */

        ++l;
        if (l > param.ltm) break;

        k0 = (i-1)*cathode.kt;

        for (k = cathode.kt; k >= 1; --k)
        {
          if (seml <= cathode.arc[k0+k]+eps && seml >= cathode.arc[k0+k+1]-eps)
          {
            factori  = (seml-cathode.arc[k0+k+1])
                     / (cathode.arc[k0+k]-cathode.arc[k0+k+1]);
            if (param.sym)
            {
              ci[l] = cathode.ci[k0+k+1] + factori*factori*(cathode.ci[k0+k]
                    - cathode.ci[k0+k+1]);
              si[l] = cathode.sis[k0+k+1] + factori*factori*(cathode.sis[k0+k]
                    - cathode.sis[k0+k+1]);
            }
            else
            {
              ci[l] = cathode.ci[k0+k+1] + factori*(cathode.ci[k0+k]
                    - cathode.ci[k0+k+1]);
              si[l] = cathode.sis[k0+k+1] + factori*(cathode.sis[k0+k]
                    - cathode.sis[k0+k+1]);
            }

            ray.temi[l] = cathode.type[k0+k];
            ray.ci[l]   = ci[l] - ci[l-1];
            ray.cj[l]   = ray.ci[l]/(si[l]-si[l-1]);
            break;
          }
        }

        /* if l < ray.lti, increment seml */

        if (seml >= arc0) ray.lti = l;
        if (l < param.ltm)
        {
          seml = (l < ray.lti1) ? seml + ray.dsem1 : seml + ray.dsem2;
          if (seml > arc0)  seml = arc0;
        }
        else break;
      }
    }
    while (1);

    if (l >= param.ltm) break;
  }

  delete_double_vector (ci, 0);
  delete_double_vector (si, 0);

}


// **********************************************************************
// **********************************************************************


/* compute_electrostatic_and_magnetic_fields for computing            */
/* both electrostatic and magnetic field components at point (zq, rq) */


void  compute_electrostatic_and_magnetic_fields(double veli)

{
  int ihite = 0, ihitm = 0;

  compute_electrostatic_field_components(veli, &ihite);

  if ( param.m == 1) compute_magnetic_field_components(&ihitm);

  ray.ihit = (ihite || ihitm) ? 1 : 0;

}


// **********************************************************************
// **********************************************************************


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

      /* if point is inside mesh element (iq, jq),                */
      /* check if trajectory hits the electrode                   */
      /* check if potential is positive                           */
      /* store the intersection point at the mid-plane of element */

      if (imeshe)
      {
        if (ele.iflag[(ele.jq-1)*ele.il+ele.iq] >= 10)
        {
          *ihite    = 1;
          break;
        }

        if (ele.vi <= 0.0)
        {
          *ihite = 1;
          break;
        }

        /* if ele.jq = 1, adjust velocity components according to potential */

        if (veli == 0.0 && ele.jq == 1)
        {
          veng1 = 2.0*param.eta*ele.vi;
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
        if (ele.uq > 1.0001)
        {
          ++ele.jq;
          if (ele.jq > ele.jl)
          {
            ele.iele  = 0;
            ele.jq = ele.jl;
            break;
          }
        }
        else if (ele.uq < -1.0001)
        {
          --ele.jq;
          if (ele.jq < 1)
          {
            *ihite    = 1;
            ele.jq = 1;
            break;
          }
        }
        else if (ele.vq > 1.0001)
        {
          --ele.iq;
          if (ele.iq < 1)
          {
            ele.iele  = 0;
            ele.iq = 1;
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


// **********************************************************************
// **********************************************************************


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
    if ((r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) >= 0.0)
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
    if ((r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) < 1.e-8*fabs(r1-r2))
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
    if ((r2-ray.rq)*(z1-ray.zq)-(r1-ray.rq)*(z2-ray.zq) <= 0.0)
    {
      ino = 1;
      break;
    }
  }

  icheck = inl * inr * ino;
  return icheck;

}


// **********************************************************************
// **********************************************************************


/* compute_field_components for computing the components          */
/* of either electrostatic fields or magnetic fields according to */
/* the arguments specified                                        */


int compute_field_components(double v[], double duv[],
    double amap[], double bmap[], int iflag[], char fflag[], double *sl,
    double *uq, double *vq, int iq, int jq, int il, double coef)

{
  int    imesh;
  int    jq0;
  double dl1, dl2, u0, v0, vi, ez, er, ezz, err, ezr, rqabs, rq0;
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
            mag.ez  = (mez1*r2s-mez2*r1s)/r2s1s - (mez1-mez2)*rq0*rq0/r2s1s;
            mag.er  = (-(mer2*r1t-mer1*r2t)
                    + (mer2*r1-mer1*r2)*rq0*rq0)*rqabs/(r12*r2s1s);
            mag.ezz = (mezz1*r2s-mezz2*r1s)/r2s1s - (mezz1-mezz2)*rq0*rq0/r2s1s;
            mag.err = (merr1*r2s-merr2*r1s)/r2s1s - (merr1-merr2)*rq0*rq0/r2s1s;
            mag.ezr = (-(mezr2*r1t-mezr1*r2t)+(mezr2*r1-mezr1*r2)*rq0*rq0)*rqabs
                    / (r12*r2s1s);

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


// **********************************************************************
// **********************************************************************


/* transfer_z_and_r_to_u_and_v for transferring coordinates (z, r) */
/* in phisical space to (u, v) on mapping plane                    */


void transfer_z_and_r_to_u_and_v(double *uq, double *vq)

{
  double za0, rb0, c0, z, r, u0, v0, u, v, dz, dr, fz, fr, gz, gr, cj;
  int    n;

  /* initialise u0 and v0 */

  za0 = ray.zq - map.a0;
  rb0 = ray.rq - map.b0;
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

    u = u0 - (fz*dz+fr*dr);
    v = v0 - (gz*dz+gr*dr);

    if (fabs(u-u0) < 1.e-5 && fabs(v-v0) < 1.e-5) break;
    if (++n > 500) break;

    u0 = u;
    v0 = v;
  } while(1);

  *uq = u;
  *vq = v;

}


// **********************************************************************
// **********************************************************************


/* set_potential_derivatives_to_u_v for setting derivatives of potential */
/* to u and v at the nodes of element (iq, jq)                           */


void set_potential_derivatives_to_u_v
     (double duv[], double v[], double amap[], double bmap[],
      int iflag[], char fflag[], int iq, int jq, int il)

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

  /* if this element is not the electrode (i.e. ieie[k] < 10), */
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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


/* compute_derivatives_at_vertices for computing the */
/* derivatives at 4 vertices of element (iq, jq)     */


void compute_derivatives_at_vertices(double uvv[], double uvc[],
     double v[], double amap[], double bmap[], int k, int iq, int jq,
     int il, int lo0, int lo1, int lo2, int lo3, int lo4)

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
       pai0   = p[23] / ai4[25];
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
            + uvv[7]) + ai2[20]*(t2b-4.0*uvv[4]+uvv[2])) / ai2[25];
     uvc[4] = -(ai4[ 5]*uvv[7] + ai4[10]*uvv[8] + ai4[15]*(t1d-uvv[3]
            + 4.0*uvv[7]) + ai4[20]*(t2d-4.0*uvv[8]+uvv[6])) / ai4[25];
  }

}


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


/* solve_full_matrix_equation for solving the full matrix equation */
/* using the gaussian elimination and backward substitution method */


void solve_full_matrix_equation(double a[], double b[], int ll)

{
  int    l0, l2, ia, i1, i2, la, lb, lc, ma, i, k, l, n;
  double x, y;

  /* set various constants */

  l0 = ll - 1;
  l2 = ll * ll;

  /* step 1 - gaussian elimination */

  ia = -ll;

  for (l = 1; l <= l0; ++l)
  {
    ia += ll;
    i1 = ia + l;
    i2 = ia + ll;
    x  = a[i1];
    if (x == 0.0) error_message ("diagonal element of matrix is zero ");

    for (i = i1; i <= i2; ++i) a[i] = a[i] / x;

    b[l] = b[l]/x;
    la   = l+1;
    ma   = (l-1)*ll;

    for (k = la; k <= ll; ++k)
    {
      ma += ll;
      y  = a[ma+l];
      for ( n = l; n <= ll; ++n) a[n+ma] -= y * a[ia+n];
      b[k] = b[k] - y*b[l];
    }
  }

  /* step 2 - backward substitution */

  b[ll] = b[ll] / a[l2];
  la = ll;
  for (l = 1; l <= l0; ++l)
  {
    la -= 1;
    lb = la * ll;
    lc = lb - l + 1;
    x  = b[la];
    i  = la;
    for (k = lc; k <= lb; ++k) x -= a[k] * b[++i];

    /* reset appropriate element of b to store the solutions */

    b[la] = x;
  }

}


// **********************************************************************
// **********************************************************************


/* compute_derivatives_at_middle_nodes for computing the */
/* derivatives at 4 middle nodes of element (iq, jq)     */


void compute_derivatives_at_middle_nodes
     (double uvm[], double uvv[], double uvc[], double v[],
     double amap[], double bmap[], int k, int iq, int jq,
     int    il, int lo0, int lo1, int lo2, int lo3, int lo4)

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
    uvm[1] =  (c2*b1-c1*b2) / t;
    uvm[3] = -(c2*a1-c1*a2) / t;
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


// **********************************************************************
// **********************************************************************


/* compute_potential_and_field for computing the accelerating terms */
/* from the potentials and derivatives at vertices of element        */


void compute_potential_and_field(double *vi, double *ez,
     double *er, double *ezz, double *err, double *ezr,
     double v[], double amap[], double bmap[], double duv[],
     double uq, double vq, double coef, int iq, int jq, int il)
       
{
  int    ii, jj, ip, k, k1, k2, l;
  double ceta, vux, vvx, vuux, vvvx, vuvx;
  double vx[26], a[26], ai[26], anu[6], anv[6], anu1[6], anv1[6],
         anu2[6], anv2[6];

  /* set some variables */

  ceta = coef * param.eta;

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


// **********************************************************************
// **********************************************************************


/* set_shape_function_and_derivatives for setting the shape function */
/* and the first and second derivatives                              */


void set_shape_function_and_derivatives
     (double an[], double an1[], double an2[], double x)

{

  double x2, x3, x4;

  x2 = x * x;
  x3 = x2 * x;
  x4 = x2 * x2;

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


// **********************************************************************
// **********************************************************************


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


// **********************************************************************
// **********************************************************************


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
              mag.imag = 0;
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


// **********************************************************************
// **********************************************************************


/* compute_next_step_of_trajectory_by_ps_method for computing the next */
/* step of trajectory using the power series method                    */


void compute_next_step_of_trajectory_by_ps_method(void)

{
  double t, tm, veq2, aeq, ds;

  /* set time step t */

  veq2 = ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq;
  t    = ray.t0;

  if (ele.iele == 1)
  {
    aeq  = sqrt(ele.ez*ele.ez + ele.er*ele.er);
    ds   = ele.sl * param.dt;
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

  /* set acceleration components x2, y2, z2, x3, y3 and z3 */

  set_acceleration_components();

  /* compute next step of trajectory using the power series method */

  ray.xq += (ray.xdotq + (0.5*ray.x2+ray.x3*t/6.0)*t)*t;
  ray.yq += (ray.ydotq + (0.5*ray.y2+ray.y3*t/6.0)*t)*t;
  ray.zq += (ray.zdotq + (0.5*ray.z2+ray.z3*t/6.0)*t)*t;

  ray.rq  = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
  ray.thq = arctan2(ray.yq, ray.xq);

  ray.xdotq += (ray.x2 + 0.5*ray.x3*t)*t;
  ray.ydotq += (ray.y2 + 0.5*ray.y3*t)*t;
  ray.zdotq += (ray.z2 + 0.5*ray.z3*t)*t;

  /* if zq >= zexit, set ray.iexit = 1 */

  if (ray.zq >= ray.zexit)  ray.iexit = 1;

}


// **********************************************************************
// **********************************************************************


void  set_acceleration_components(void)

{
  double cthq, sthq, cthq2, sthq2, ex, ey, exx, eyy, exy, exz, eyz,
         ext, eyt, ezt;

  /* set sine and cosine values of ray.thq */

  cthq  = cos(ray.thq);
  sthq  = sin(ray.thq);
  cthq2 = cthq * cthq;
  sthq2 = sthq * sthq;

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


// **********************************************************************
// **********************************************************************


/* calculate_intersection_point for calculating the z and r coordinates */
/* for the intersection point between a sub ray tube and the mid plane  */


void calculate_intersection_point(double *x0, double *y0,
     int *i0, double zc, double rc, double alpha, double r,
     int j, double asign)

{
  int    i, ij0, ij;
  double z0, r0, zx, rx, z1, r1, z2, r2, xc, yc, sc1, sc2, s12;

  /* set an integer ij0 */

  ij0 = (j + j - 1) * ele.ip;

  /* set z and r coordinates of the ray tube (z0, r0) */
  /* zx and rx are the coordinates at one point on ray tube cross section */

  z0 = zc - asign*r*sin(alpha);
  r0 = rc + asign*r*cos(alpha);
  zx = z0 + 0.001*cos(alpha);
  rx = r0 + 0.001*sin(alpha);

  /* loop along the mid plane of elements from ele.il to 1 to find */
  /* the intersection point with the ray tube                      */

  for (i = ele.il; i >= 1; --i)
  {
    ij = ij0 + i + i - 1;
    z1 = ele.z[ij];
    r1 = ele.r[ij];
    z2 = ele.z[ij+2];
    r2 = ele.r[ij+2];
    set_intersection_coordinates_between_two_lines
      (&xc, &yc, z0, r0, zx, rx, z1, r1, z2, r2);
    if (yc < 0)  set_intersection_coordinates_between_two_lines
                 (&xc, &yc, z0, r0, zx, rx, z1, -r1, z2, -r2);
   
    sc1 = calculate_line_length(xc, fabs(yc), z1, r1);
    sc2 = calculate_line_length(xc, fabs(yc), z2, r2);
    s12 = calculate_line_length(z1, r1, z2, r2);

    if (sc1 <= s12 && sc2 <= s12)
    {
      *x0 = xc;
      *y0 = yc;
      *i0 = i;
    }
  }

}


// **********************************************************************
// **********************************************************************


void compute_trajectories_by_rk_method(void)

{
  int    itraj;
  double zrx[3];

  if (param.st)
  {
    printf("\nSave Trajectories on the following binary file\n\n");
    ray_file = open_one_file(param.root, "ray", "wb+");
  }

  set_initial_conditions_for_trajectories(param.ltm, 1);

  initialise_raytrace_values();

  ray.lexit = 0; /* initialise number of rays reaching exit plane to zero */

  /* loop for each trajectory */

  printf("\n");
  for (itraj = 1; itraj <= param.ltm; ++itraj)
  {
    printf("Computing trajectory by Runge-Kutta method (Ray No. %3ld)\r",
           itraj);
    fflush(stdout);

    set_initial_velocity_of_trajectory(itraj); /* set initial velocity */

    ray.zrint[1] = ray.zct[itraj];
    ray.zrint[2] = ray.rct[itraj];

    compute_one_trajectory_by_rk_method();

    /* record the coordinates and slopes at exit plane */

    record_trajectory_conditions_at_exit_plane(itraj);
  }
  printf("\n");

  /* write the end sign on ray_file */

  if (param.st)
  {
    zrx[1] = -1.e8;
    zrx[2] = -1.e8;
    ++ray.itstep;
    direct_access_write (ray_file, ray.itstep, ray.recl, zrx, 1, 2);
  }

}


/**********************************************************************/
/**********************************************************************/


void  compute_one_trajectory_by_rk_method(void)

{
  double zp, xp, yp, zdotp, xdotp, ydotp, zp1;
  double t, tm, tf, veq2, aeq, ds;
  double cdz1, cdx1, cdy1, cz1, cx1, cy1;
  double cdz2, cdx2, cdy2, cz2, cx2, cy2;
  double cdz3, cdx3, cdy3, cz3, cx3, cy3;
  double cdz4, cdx4, cdy4, cz4, cx4, cy4;
  double *zrx, *zrx2;
  int    iend, iflag = 1;
  int    i, istep = 4;

  /* if param.st, allocate array zrx for storing z and r coordinates */

  if (param.st)
    zrx = new_double_vector (0, 2*iflag*ray.nstep+2);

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

    compute_electrostatic_and_magnetic_fields(0.0);

    if (ray.ihit) break;
    if (ele.iele == 0 && mag.imag == 0)  break;

    /* set time step t */

    iend = 0;

    veq2 = ray.xdotq*ray.xdotq+ray.ydotq*ray.ydotq+ray.zdotq*ray.zdotq;
    t = ray.t0;

    if (ele.iele == 1)
    {
      aeq  = sqrt(ele.ez*ele.ez + ele.er*ele.er);
      ds   = ele.sl * param.dt;
      if (aeq*ds > 1.e-5*veq2)  t = (-sqrt(veq2)+sqrt(veq2+2.0*aeq*ds))/aeq;
      else if (veq2 > 0.0)  t = ds/sqrt(veq2);
      ray.t0 = t;
    }

    if (mag.imag == 1)
    {
      ds   = mag.sl * param.dt;
      tm = t;
      if (veq2 > 0.0)  tm = ds/sqrt(veq2);
      if (ele.iele != 1 || (ele.iele && tm < t))  t = tm; 
    }

    /* compute field components - 1 */

    start:
    if (iend != 0)
    {
      ray.zq    = zp;
      ray.rq    = ray.rp;
      ray.xq    = xp;
      ray.yq    = yp;
      ray.zdotq = zdotp;
      ray.xdotq = xdotp;
      ray.ydotq = ydotp;
   
      compute_electrostatic_and_magnetic_fields(0.0);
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
      iend = 1;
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
    compute_electrostatic_and_magnetic_fields(0.0);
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
      iend = 1;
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
    compute_electrostatic_and_magnetic_fields(0.0);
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
      iend = 1;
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
    compute_electrostatic_and_magnetic_fields(0.0);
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
    else
    {
      tf = (ray.zexit-zp)/(zp1-zp);
      iend = 1;
    }
    ray.zq    = zp + tf*(cz1+cz2+cz2+cz3+cz3+cz4)/6.0;
    ray.xq    = xp + tf*(cx1+cx2+cx2+cx3+cx3+cx4)/6.0;
    ray.yq    = yp + tf*(cy1+cy2+cy2+cy3+cy3+cy4)/6.0;
    ray.zdotq = zdotp + tf*(cdz1+cdz2+cdz2+cdz3+cdz3+cdz4)/6.0;
    ray.xdotq = xdotp + tf*(cdx1+cdx2+cdx2+cdx3+cdx3+cdx4)/6.0;
    ray.ydotq = ydotp + tf*(cdy1+cdy2+cdy2+cdy3+cdy3+cdy4)/6.0;

    ray.rq    = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
    ray.thq   = arctan2(ray.yq, ray.xq);

    /* record the z and r coordinates on array zrx */

    if (param.st)
    {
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
  }
  while (iend == 0);

  /* set the initial coordinates on array zrx */

  if (param.st)
  {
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
  }

  if (param.st)
  {
    delete_double_vector (zrx, 0);
    if (iflag > 1) delete_double_vector (zrx2, 0);
  }

}


/**********************************************************************/
/**********************************************************************/


/* record_trajectory_conditions_at_exit_plane for recording */
/* the coordinates and slopes at exit plane and checking    */
/* the energy conservation                                  */

void record_trajectory_conditions_at_exit_plane(int itraj)

{
  double rdotq;

  if (ray.ihit == 0 && (ele.iele == 1 || mag.imag == 1))
  {
    /* record the trajectory coordinates and slopes at exit plane */

    if (param.m == 1)
    {
      ray.rexit[itraj] = ray.rq;
      rdotq = sqrt(ray.xdotq*ray.xdotq + ray.ydotq*ray.ydotq);
      ray.sexit[itraj] = (ray.rq >= ray.rp)
                       ? rdotq/ray.zdotq : -rdotq/ray.zdotq;
    }
    else
    {
      ray.rexit[itraj] = ray.xq;
      ray.sexit[itraj] = ray.xdotq/ray.zdotq;
    }
    ray.lexit = itraj;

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
  int offset, offset2, nobj, is1, ie1;

  offset = (recno-1)*recl;

  nobj = 2*ray.nstep;  /* maximum integer which the buffer handles */

  offset2 = nobj*sizeof(double);

  for (is1 = is; is1 <= ie; is1 += nobj)
  {
    ie1 = is1 + nobj - 1;
    if (ie1 > ie)  ie1 = ie;

    ier = fseek (fp, offset, SEEK_SET );
    if (ier==-1)
    {
      printf("recl    %5ld \n",   recl);
      printf("recno   %5ld \n",  recno);
      printf("offset  %5ld \n", offset);
      error_message("in fseek in direct access write");
    }

    ier = fwrite ((void*)&a[is1], sizeof(double), (int)(ie1-is1+1), fp);
    if (ier==-1) error_message("in write in direct access write");
    offset += offset2;
  }

}


/**********************************************************************/
/**********************************************************************/


      /* Step 3 - Compute the Optical Properties of the Source */


void compute_optical_properties(void)

{
  if (ray.icutoff != 1)
  {
    printf("\nStep 3 - Computing Optical Properties of Source\n\n");

    compute_paraxial_properties();

    compute_spherical_aberration();

    compute_chromatic_aberration();
  }

}


/**********************************************************************/
/**********************************************************************/


void compute_paraxial_properties(void)

{

  if (ray.icutoff != 1)
  {

    /* set the potentials and the second-order derivative to r */
    /* on the z-axis                                           */

    set_potentials_and_derivatives_on_axis();

    /* compute various paraxial rays */

    compute_paraxial_rays();
  }

}


/**********************************************************************/
/**********************************************************************/


/* set_potentials_and_derivatives_on_axis for setting the values */
/* potentials and second-order derivatives to r on the axis      */

void set_potentials_and_derivatives_on_axis(void)

{
  int    i, j, k, l;
  double uq, vq, vi, ez, er, ezz, err, ezr;

  /* set electrostatic potentials and second-order derivatives to r */
  /* at each mesh point on the z axis                               */

  i  =  ele.il;
  k  =  0;
  l  =  0;
  vq = -1.0;
  for (j = 1; j <= ele.jl; ++j)
  {
    ++l;
    k += ele.ip;
    parax.zele[l] = ele.z[k];
    parax.vele[l] = param.eta*ele.vrel[k];
    if (ele.fflag[j*ele.il] == '0')  set_potential_derivatives_to_u_v
    (ele.duv, ele.vrel, ele.amap, ele.bmap, ele.iflag, ele.fflag, i, j, ele.il);

    uq = -1.0;
    compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr,
        ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il);
    parax.vrre[l] = err;
    
    ++l;
    k += ele.ip;
    parax.zele[l] = ele.z[k];
    parax.vele[l] = param.eta*ele.vrel[k];

    uq = 0.0;
    compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr,
        ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il);
    parax.vrre[l] = err;

    if (j == ele.jl)
    {
      ++l;
      k += ele.ip;
      parax.zele[l] = ele.z[k];
      parax.vele[l] = param.eta*ele.vrel[k];

      uq = 1.0;
      compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr,
          ele.vrel, ele.amap, ele.bmap, ele.duv, uq, vq, 1.0, i, j, ele.il);
      parax.vrre[l] = err;
    }
  }

  /* set magnetic scalar potentials and second-order derivatives to r */
  /* at each mesh point on the z axis                                 */

  if (param.m == 1)
  {
    if (mag.iaxb == 0)
    {
      i  =  mag.il;
      k  =  0;
      l  =  0;
      vq = -1.0;
      for (j = 1; j <= mag.jl; ++j)
      {
        ++l;
        k += mag.ip;
        parax.zmag[l] = mag.z[k];
        parax.vmag[l] = constant.mu0*param.eta*mag.v[k];
        if (mag.fflag[j*mag.il] == '0')  set_potential_derivatives_to_u_v
        (mag.duv, mag.v, mag.amap, mag.bmap, mag.iflag, mag.fflag, i, j, mag.il);

        uq = -1.0;
        compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr, mag.v,
            mag.amap, mag.bmap, mag.duv, uq, vq, constant.mu0, i, j, mag.il);
        parax.vrrm[l] = err;
    
        ++l;
        k += mag.ip;
        parax.zmag[l] = mag.z[k];
        parax.vmag[l] = constant.mu0*param.eta*mag.v[k];

        uq = 0.0;
        compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr, mag.v,
            mag.amap, mag.bmap, mag.duv, uq, vq, constant.mu0, i, j, mag.il);
        parax.vrrm[l] = err;

        if (j == mag.jl)
        {
          ++l;
          k += mag.ip;
          parax.zmag[l] = mag.z[k];
          parax.vmag[l] = constant.mu0*param.eta*mag.v[k];

          uq = 1.0;
          compute_potential_and_field(&vi, &ez, &er, &ezz, &err, &ezr, mag.v,
            mag.amap, mag.bmap, mag.duv, uq, vq, constant.mu0, i, j, mag.il);
          parax.vrrm[l] = err;
        }
      }
    }
    else
      for (j = 1; j <= ele.jp; ++j)  parax.zmag[j] = parax.zele[j];
  }

}


/**********************************************************************/
/**********************************************************************/


/* compute_paraxial_rays for computing the paraxial rays to obtain */
/* size and position of virtual corssover                          */


void compute_paraxial_rays(void)

{
  double rq0, rc0, alpha, vc0, dv0, dvv, dvv0;
  double ra, za, sa, radot, rb, zb, sb, rbdot, ajac, ajac0, zc, rc, sc, rcdot;
  int    kt, l;
  double *s, *t, *u;
  int    jmm;

  if (param.m != 1)  jmm = arrd.jmm;
  else  jmm = (arrd.jmm > arrd.jmml) ? arrd.jmm : arrd.jmml;

  s = new_double_vector (0, jmm+1);
  t = new_double_vector (0, jmm+1);
  u = new_double_vector (0, jmm+1);

  /* set rq0   = off-axis distance at cathode      */
  /*     rc0   = cathode tip radius                */
  /*     alpha = initial angle of paraxial ray rb  */
  /*     vc0   = initial vertical velocity         */
  /*     zend  = end position                      */
  /*     dv0   = initial energy spread ( = 0.03 V) */
  /*     dvv0  = eta * dv0 / vfinal                */

  rq0 = ele.r[ele.ip-1];
  rc0 = cathode.rcc[ele.ip-1];

  alpha = (rc0 == 0.0) ? 0.0 : asin(rq0/rc0);

  vc0   = sqrt(2.0*param.eta*param.dv);
  if (param.m != 1) parax.zend = parax.zele[ele.jp];
  else parax.zend = (parax.zele[ele.jp] > parax.zmag[mag.jp])
                  ? parax.zele[ele.jp] : parax.zmag[mag.jp];
  dv0   = 0.03;
  dvv0  = dv0*param.eta/parax.vele[ele.jp];

  /* set the axial derivatives of electrostatic potentials */

  set_axial_derivatives_of_potentials
    (parax.zele, parax.vele, parax.vze, s, t, u, ele.jp);
  set_axial_derivatives_of_potentials
    (parax.zele, parax.vze, parax.vzze, s, t, u, ele.jp);
  set_axial_derivatives_of_potentials
    (parax.zele, parax.vrre, parax.vrrze, s, t, u, ele.jp);

  /* set cubic spline coefficients for electrostatic potentials */

  set_spline_coefficient(parax.zele,   parax.vze,   parax.svz, ele.jp, t, u);
  set_spline_coefficient(parax.zele,  parax.vzze,  parax.svzz, ele.jp, t, u);
  set_spline_coefficient(parax.zele,  parax.vrre,  parax.svrr, ele.jp, t, u);
  set_spline_coefficient(parax.zele, parax.vrrze, parax.svrrz, ele.jp, t, u);

  /* set magnetic potentials and derivatives */

  if (param.m == 1)
  {
    if (mag.iaxb == 0)
    {
      if (mag.ksv == 1)
        set_axial_derivatives_of_potentials
          (parax.zmag, parax.vmag, parax.b, s, t, u, mag.jp);
      else
        set_axial_b_from_vector_potential();
    }
    else
    {
      mag.jp = arrd.jmm;
      interpolate_flux_densities(mag.z0, mag.b0, mag.jmaxb, parax.zmag, parax.b, mag.jp);
    }

    set_axial_derivatives_of_potentials
        (parax.zmag, parax.b, parax.bz, s, t, u, mag.jp);
    set_axial_derivatives_of_potentials
        (parax.zmag, parax.bz, parax.bzz, s, t, u, mag.jp);

    set_spline_coefficient(parax.zmag,   parax.b,   parax.sb, mag.jp, t, u);
    set_spline_coefficient(parax.zmag,  parax.bz,  parax.sbz, mag.jp, t, u);
    set_spline_coefficient(parax.zmag, parax.bzz, parax.sbzz, mag.jp, t, u);
  }

  /* initialise the time step control factor t0 = dt */

  parax.t0 = param.dt;
  kt = 1;

  /* compute two paraxial rays ra and rb                               */
  /* ra = ray starting on the axis with the transverse velocity vc0    */
  /* rb = ray starting at the off-axis distance rq0 with zero velocity */

  do
  {
    /* for paraxial ray ra */

    ray.zq    = parax.zele[1];
    ray.xq    = 0.0;
    ray.yq    = 0.0;
    ray.zdotq = 0.0;
    ray.xdotq = vc0;
    ray.ydotq = 0.0;
    compute_one_paraxial_ray(&ra, &za, &sa, &radot);
    parax.raexit  = ra;
    parax.radexit = sa;

    /* for paraxial ray rb */

    ray.zq = (rc0 >= 0.0) ? parax.zele[1] : parax.zele[1] - rc0*(1.0-cos(alpha));
    ray.xq = rq0;
    ray.yq = 0.0;
    ray.zdotq = 0.0;
    ray.xdotq = 0.0;
    ray.ydotq = 0.0;
    compute_one_paraxial_ray(&rb, &zb, &sb, &rbdot);
    parax.slope = rbdot/(ray.zdotq*rq0);

    /* check if the jacobian of paraxial equation keeps constant */

    ajac0 = rq0*vc0;
    ajac  = fabs(radot*rb - ra* rbdot);
    if (ajac0/ajac > 0.995 && ajac0/ajac < 1.005) break;
    printf("Computing paraxial ray - Cycle No. %2d\r", kt);
    fflush(stdout);
    parax.t0 *= 0.5;
    ++kt;
  }
  while (kt < 5);
  if (kt > 1) printf("\n");

  parax.zcross = zb;
  parax.dcross = 2.0*fabs((za-zb)*sa);

  /* compute five paraxial rays with different initial energies */

  for (l = 1; l <= 5; ++l)
  {
    dvv = (double)l*sqrt(2.0*param.eta*dv0);

    ray.zq = (rc0 >= 0.0) ? parax.zele[1] : parax.zele[1] - rc0*(1.0-cos(alpha));
    ray.xq = rq0;
    ray.yq = 0.0;
    ray.zdotq = dvv * cos(alpha);
    ray.xdotq = dvv * sin(alpha);
    ray.ydotq = 0.0;
    compute_one_paraxial_ray(&rc, &zc, &sc, &rcdot);
    parax.zchx[l] = zc;
    parax.sdvv[l] = (double)l * sqrt(dvv0);
  }

  delete_double_vector (s, 0);
  delete_double_vector (t, 0);
  delete_double_vector (u, 0);

}


/**********************************************************************/
/**********************************************************************/


/* set_axial_derivatives_of_potentials for setting the axial derivatives */
/* using a cubic spline technique                                        */


void set_axial_derivatives_of_potentials
     (double z[], double v[], double v1[],
      double s[], double t[], double u[], int n)

{
  int   i;

  /* calculate cubic spline coefficient s */

  set_spline_coefficient(z, v, s, n, t, u);

  /* calculate derivatives v[] */

  for (i = 1; i < n; ++i)
  v1[i] = (v[i+1]-v[i])/u[i] - (s[i]+s[i]+s[i+1])*u[i]/6.0;
  v1[n] = (v[n]-v[n-1])/u[n-1] + s[n-1]*u[n-1]/6.0;

}


/**********************************************************************/
/**********************************************************************/


void set_axial_b_from_vector_potential(void)

{
  int    i, j, ipjp;
  double r1, r2, v1, v2;

  ipjp = mag.ip*mag.jp;
  j    = 0;
  for (i = mag.ip; i <= ipjp; i += mag.ip)
  {
    ++j;
    r1 = mag.r[i-1];
    r2 = mag.r[i-2];
    v1 = mag.v[i-1];
    v2 = mag.v[i-2];
    parax.b[j] = param.eta*(v1*r2*r2*r2/r1-v2*r1*r1*r1/r2)
               / (0.5*r1*r2*(r2*r2-r1*r1));
  }

}


/**********************************************************************/
/**********************************************************************/


void set_spline_coefficient(double z[], double v[], double s[],
     int n, double t[], double u[])

{
  int    i, j, n1, i0;
  double p;

  /* set interval u[] */

  n1 = n - 1;
  for (i = 1; i <= n1; ++i)  u[i] = z[i+1] - z[i];

  /* set coefficients s and t for symmetric matrix equation */

  for (i = 2; i <= n1; ++i)
  {
    s[i] = 6.0*((v[i+1]-v[i])/u[i] - (v[i]-v[i-1])/u[i-1]);
    t[i] = 2.0*(u[i-1]+u[i]);
  }

  /* solve symmetric matrix equation */
  /* the solution overwrites s[]     */

  /* Gaussian elimination */

  for (i = 3; i <= n1; ++i)
  {
    i0   = i - 1;
    p    = u[i0]/t[i0];
    s[i] -= p*s[i0];
    t[i] -= p*u[i0];
  }

  /* backward substitution */

  s[n1] = s[n1]/t[n1];
  for (j = 2; j < n1; ++j)
  {
    i    = n - j;
    s[i] = (s[i]-u[i]*s[i+1])/t[i];
  }

  /* insert zero end curvature conditions s[1] = s[n] = 0 */

  s[1] = 0.0;
  s[n] = 0.0;

}


// **********************************************************************
// **********************************************************************


void compute_one_paraxial_ray(double *rp, double *zp,
     double *sp, double *rpdot)

{
  double b0, bz0, bzz0, signdot;
  int    ja;

  /* set the initial acceleration components */

  ray.z2 = parax.vze[1];
  ray.x2 = parax.vrre[1]*ray.xq;
  ray.y2 = 0.0;
  ray.z3 = parax.vzze[1]*ray.zdotq;
  ray.x3 = parax.vrre[1]*ray.xdotq + parax.vrrze[1]*ray.xq*ray.zdotq;
  ray.y3 = 0.0;

  /* add the terms due to magnetic lens */

  if (param.m == 1)
  {
    ja = 1;
    if (ray.zq >= parax.zmag[1] && ray.zq <= parax.zmag[mag.jp])
    {
      interpolate_fields(  &b0, parax.zmag,   parax.b,   parax.sb, &ja);
      interpolate_fields( &bz0, parax.zmag,  parax.bz,  parax.sbz, &ja);
      interpolate_fields(&bzz0, parax.zmag, parax.bzz, parax.sbzz, &ja);
      ray.y2 += b0*ray.xdotq + 0.5*bz0*ray.xq*ray.zdotq;
      ray.y3 += (0.5*bzz0*ray.xq*ray.zdotq + 1.5*bz0*ray.xdotq)*ray.zdotq
              + 0.5*bz0*ray.xq*ray.z2 + b0*ray.x2;
    }
  }

  /* solve paraxial motion equation */

  solve_paraxial_motion_equation(&signdot);
  *rp    = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
  *rpdot = signdot*sqrt(ray.xdotq*ray.xdotq + ray.ydotq*ray.ydotq);
  *sp    = *rpdot/ray.zdotq;
  *zp    = parax.zend - *rp / *sp;

}


// **********************************************************************
// **********************************************************************


/* interpolate_fields for interpolating the field values */
/* using the cubic spline method                         */


void interpolate_fields(double *vi, double z[], double v[],
     double s[], int *ja)

{
  int    j, j1;
  double h, a, b, c, d, e1, e2;

  /* initialise j */

  j  = *ja;

  /* calculate interpolation coefficients */

  do
  {
    j1 = j + 1;
    
    if (ray.zq >= z[j] && ray.zq <= z[j1])
    {
      h   = z[j1] - z[j];
      a   = s[j]/(6.0*h);
      b   = s[j1]/(6.0*h);
      c   = v[j]/h  - s[j]*h/6.0;
      d   = v[j1]/h - s[j1]*h/6.0;
      e1  = z[j1] - ray.zq;
      e2  = ray.zq - z[j];
      *vi = (a*e1*e1+c)*e1 + (b*e2*e2+d)*e2;
      break;
    }
    else ++j;
  }
  while (1);
  *ja = j;

}


// **********************************************************************
// **********************************************************************


void solve_paraxial_motion_equation(double *signdot)

{
  int    iend;
  int    jele, jmag;
  double h, signs;

  /* initialise index values for electrostatic source and magnetic lens */

  jele = 1;
  jmag = 1;
  h    = parax.zele[2]-parax.zele[1];

  /* compute next step of paraxial ray */
  do
  {
    iend     = compute_next_step_of_paraxial_ray(h, &signs);
    *signdot = signs;
    if (iend == 1) break;

    /* compute acceleration components in paraxial equation */

    acceleration_components_for_paraxial_ray(&h, &jele, &jmag);
  }
  while (1);

}


// **********************************************************************
// **********************************************************************


/* compute_next_step_of_paraxial_ray for computing the next step */
/* of paraxial ray using the power series method              */


int compute_next_step_of_paraxial_ray(double h, double *signs)

{
  int    iend;
  double t, t1, zp, xp, yp, f, fdot, dt, rq, rp;

  /* initialise iend = 0 and set time step t */

  iend = 0;
  t = (ray.z2 == 0.0) ? parax.t0*h/ray.zdotq
    : parax.t0*(sqrt(ray.zdotq*ray.zdotq+2.*ray.z2*h)-ray.zdotq)/ray.z2;
/*xz*/ if (t <= 0.0) t = parax.t0*h/ray.zdotq;

  /* adjust time step, when paraxial ray reaches parax.zend */

  zp = ray.zq + (ray.zdotq + (0.5*ray.z2+ray.z3*t/6.0)*t)*t;
  if (zp > parax.zend)
  {
    t1 = t;
    t  = (parax.zend-ray.zq) / ray.zdotq;
    do
    {
      f    = ray.zq + (ray.zdotq+(0.5*ray.z2+ray.z3*t/6.0)*t)*t - parax.zend;
      fdot = ray.zdotq + (ray.z2+0.5*ray.z3*t)*t;
      dt   = - f/fdot;
      t   += dt;
    }
    while (fabs(dt) > 1.e-6*t1);
    iend = 1;
  }

  /* compute next step of paraxial ray */

  ray.zq    += (ray.zdotq + (0.5*ray.z2+ray.z3*t/6.0)*t)*t;
  xp         = ray.xq + (ray.xdotq+(0.5*ray.x2+ray.x3*t/6.0)*t)*t;
  yp         = ray.yq + (ray.ydotq+(0.5*ray.y2+ray.y3*t/6.0)*t)*t;
  ray.zdotq += (ray.z2 + 0.5*ray.z3*t)*t;
  ray.xdotq += (ray.x2 + 0.5*ray.x3*t)*t;
  ray.ydotq += (ray.y2 + 0.5*ray.y3*t)*t;
  rp         = sqrt(xp*xp + yp*yp);
  rq         = sqrt(ray.xq*ray.xq + ray.yq*ray.yq);
  *signs     = (rp < rq) ? -1.0 : 1.0;
  ray.xq     = xp;
  ray.yq     = yp;

  return iend;

}


// **********************************************************************
// **********************************************************************


/* acceleration_components_for_paraxial_ray for computing acceleration */
/* components for paraxial rays                                        */


void acceleration_components_for_paraxial_ray
     (double *h, int *jele, int *jmag)

{
  int    ja, jb;
  double vzq, vzzq, vrrq, vrrzq, bq, bzq, bzzq, hele, hmag;

  /* set acceleration components for electrostatic field */

  ja = *jele;
  jb = *jmag;

  if (ray.zq < parax.zele[1] || ray.zq > parax.zele[ele.jp])
  {
    ray.z2 = 0.0;
    ray.x2 = 0.0;
    ray.y2 = 0.0;
    ray.z3 = 0.0;
    ray.x3 = 0.0;
    ray.y3 = 0.0;
    hele   = 1.e5;
  }
  else
  {
    interpolate_fields(  &vzq, parax.zele,   parax.vze,   parax.svz, &ja);
    interpolate_fields( &vzzq, parax.zele,  parax.vzze,  parax.svzz, &ja);
    interpolate_fields( &vrrq, parax.zele,  parax.vrre,  parax.svrr, &ja);
    interpolate_fields(&vrrzq, parax.zele, parax.vrrze, parax.svrrz, &ja);
    *jele = ja;
    hele  = parax.zele[ja+1] - parax.zele[ja];

    ray.z2 = vzq;
    ray.x2 = vrrq*ray.xq;
    ray.y2 = vrrq*ray.yq;
    ray.z3 = vzzq*ray.zdotq;
    ray.x3 = vrrq*ray.xdotq + vrrzq*ray.xq*ray.zdotq;
    ray.y3 = vrrq*ray.ydotq + vrrzq*ray.yq*ray.zdotq;
  }

  /* set acceleration components for magnetic field */

  if (param.m == 1)
  {
    if (ray.zq >= parax.zmag[1] && ray.zq <= parax.zmag[mag.jp])
    {
      interpolate_fields(  &bq, parax.zmag,   parax.b,   parax.sb, &jb);
      interpolate_fields( &bzq, parax.zmag,  parax.bz,  parax.sbz, &jb);
      interpolate_fields(&bzzq, parax.zmag, parax.bzz, parax.sbzz, &jb);
      *jmag = jb;
      hmag  = parax.zmag[jb+1] - parax.zmag[jb];

      ray.x2 -= 0.5*bzq*ray.yq*ray.zdotq + bq*ray.ydotq;
      ray.y2 += 0.5*bzq*ray.xq*ray.zdotq + bq*ray.xdotq;
      ray.x3 -= (0.5*bzzq*ray.yq*ray.zdotq+2.*bzq*ray.ydotq)*ray.zdotq
              + 0.5*bzq*ray.yq*ray.z2 + bq*ray.y2;
      ray.y3 += (0.5*bzzq*ray.xq*ray.zdotq+2.*bzq*ray.xdotq)*ray.zdotq
              + 0.5*bzq*ray.xq*ray.z2 + bq*ray.x2;
    }
    else  hmag = 1.e5;
  }
  else    hmag = 1.e5;

  *h = (hele < hmag) ? hele : hmag;

}


// **********************************************************************
// **********************************************************************


void compute_spherical_aberration(void)

{
  int    l;
  double dsl, dslsign, *slg, *zx;

  slg = new_double_vector (0, arrd.lmax+1);
  zx  = new_double_vector (0, arrd.lmax+1);

  /* reset lexit = number of trajectories used to compute spherical ab */

  if (ray.lti1 < ray.lexit)  ray.lexit = ray.lti1;

  /* if lexit >= 5, compute the spherical aberration coefficients */

  if (ray.lexit >= 5)
  {

    /* set gaussian ray slopes at exit plane */

    dslsign = ray.sexit[1]+ray.sexit[2]+ray.sexit[3];
    dsl = (dslsign >= 0.0) ? fabs(parax.slope*ray.rct[1])
                           : -fabs(parax.slope*ray.rct[1]);

    for (l = 1; l <= ray.lexit; ++l)  slg[l] = (double)l * dsl;

    /* set the crossover positions of each trajectory */
  
    for (l = 1; l <= ray.lexit; ++l)
      if (ray.sexit[l] != 0.0) zx[l] = ray.zexit - ray.rexit[l]/ray.sexit[l];

    /* evaluate the thrd- and fifth-order spherical aberration coefficients */

    evaluate_third_and_fifth_spherical_ab(zx, slg);
  }
  else  printf("Too few trajectories at exit plane to compute spherical ab");

  delete_double_vector (slg, 0);
  delete_double_vector (zx, 0);

}


// **********************************************************************
// **********************************************************************


/* evaluate_third_and_fifth_spherical_ab for evaluating the third and       */
/* fifth-order spherical aberration coefficients using the least fit method */


void evaluate_third_and_fifth_spherical_ab(double zx[], double slg[])

{
  double *slg2, as[4];
  int    l;

  slg2 = new_double_vector (0, arrd.lmax+1);

  /* set slg2  = slg * slg */

  for (l = 1; l <= ray.lexit; ++l)  slg2[l] = slg[l]*slg[l];

  /* evaluate sphericall aberration coefficients cs3 and cs5 */
  /* to fitt the range of trajectories from 1 to ray.lexit   */

  least_fit_polynomial(zx, slg2, as, ray.lexit, 3);
  ray.cs3 = -as[2];
  ray.cs5 = -as[3];

  delete_double_vector (slg2, 0);

}


// **********************************************************************
// **********************************************************************


/* least_fit_polynomial for setting the polynomial coefficients */
/* using the least squares fit method                           */


void least_fit_polynomial(double z[], double s[], double a[],
     int l, int n)

{
  int    i, j, k, m;
  double xn[10], yn[4], ysum, xsum;

  /* set arrays xn and yn */

  k = 0;
  for (i = 1; i <= n; ++i)
  {
    ysum = 0.0;
    for (j = 1; j <= l; ++j)  ysum += z[j] * pow(s[j], (double)(i-1));
    yn[i] = ysum;
    for (m = 1; m <= n; ++m)
    {
      ++k;
      xsum = 0.0;
      for (j = 1; j <= l; ++j) xsum += pow(s[j], (double)(i+m-2));
      xn[k] = xsum;
    }
  }

  /* solve full matrix equation using Gaussian elimination method */

  solve_full_matrix_equation(xn, yn, n);

  /* set values yn to array a */

  for (i = 1; i <= n; ++i)  a[i] = yn[i];

}


// **********************************************************************
// **********************************************************************


void  compute_chromatic_aberration(void)

{
  double a[4];

  least_fit_polynomial(parax.zchx, parax.sdvv, a, 5, 3);

  parax.cc0 = a[2];
  parax.cc1 = a[3];

}


// **********************************************************************
// **********************************************************************


         /* Step 4 - Write Out the Computed Results */


void write_out_results(void)

{
  printf("\nStep 4 - Writing Out Results\n\n");

  write_out_optical_properties();

}


// **********************************************************************
// **********************************************************************


void write_out_optical_properties(void)

{
  int    l;
  double zcross;

  /* write out titles and headings on opt_file */

  fputs (title.titlee, opt_file);

  if (param.m == 1)
  {
    fputs (title.titlem, opt_file);
    if (param.units == 'u')
    fprintf (opt_file,"Magnetic lens displacement = %10.3f um", 1.e6*mag.zml);
    else
    fprintf (opt_file,"Magnetic lens displacement = %10.3f mm", 1.e3*mag.zml);
    fprintf (opt_file,"  Excitation = %10.2f AT\n",mag.at);
  }
  else fprintf(opt_file,"\n\n");

  /* if Emission current == 0, write a signal */

  if (ray.icutoff == 1)
  {
    printf("\nEmission current = 0\n");
    fprintf(opt_file,"\nEmission current = 0\n");
    exit (1);
  }

  /* write out optical properties of source */

  fprintf(opt_file, "\nOptical Properties of Source :\n\n\n");

  fprintf(opt_file, "Diameter of virtual crossover (um) =%16.6f\n\n",
          1.e6*parax.dcross);
  if (param.units == 'u')
  fprintf(opt_file, "Position of virtual crossover (um) =%16.6f\n\n",
          1.e6*parax.zcross);
  else
  fprintf(opt_file, "Position of virtual crossover (mm) =%16.6f\n\n",
          1.e3*parax.zcross);

  /* write out spherical aberration coefficients */

  fprintf(opt_file, "Spherical ab coefficient (3rd)(mm) =%16.7e\n",
          1.e3*ray.cs3);
  fprintf(opt_file, "                         (5th)(mm) =%16.7e\n\n",
          ray.cs5);

  /* write out chromatic aberration coefficients */

  fprintf(opt_file, "Chromatic ab coefficient (1/2)(mm) =%16.7e\n",
          1.e3*parax.cc0);
  fprintf(opt_file, "                         ( 1 )(mm) =%16.7e\n\n",
          1.e3*parax.cc1);

  /* write out the cross position and slope of typical thermal ray */

  fprintf(opt_file, "Slope of Thermal ray               =%16.7e\n\n",
          parax.radexit);
  zcross = (parax.radexit == 0.0) ? -1.e6 : ray.zexit-parax.raexit/parax.radexit;
  fprintf(opt_file, "Zcross of Thermal ray         (mm) =%16.7e\n\n",
          1.e3*zcross);

  /* write out a table of cathode current densities, trajectory corssovers */
  /* and trajectory slopes at exit plane                                   */

  if (ray.lexit > 0)
  {
    fprintf (opt_file, "\nCathode Current Densities, Trajectory Crossovers");
    fprintf (opt_file, " and Exit Slopes :\n\n");
    if (param.units == 'u')
    {
      fprintf (opt_file, "  Zcathode(um)  Rcathode(um)  Jc(A/cm**2)");
      fprintf (opt_file, "      Zcross(um)          Slope E-type\n\n");
    }
    else
    {
      fprintf (opt_file, "  Zcathode(mm)  Rcathode(mm)  Jc(A/cm**2)");
      fprintf (opt_file, "      Zcross(mm)          Slope E-type\n\n");
    }

    for (l = 1; l <= ray.lexit; ++l)
    {
      zcross = (ray.sexit[l] == 0.0) ? -1.e6 : ray.zexit-ray.rexit[l]/ray.sexit[l];

      if (param.units == 'u')
      fprintf(opt_file,"%14.8f%14.8f%13.5e%16.7e%15.7e    %c\n",
              1.e6*ray.zct[l],1.e6*ray.rct[l],1.e-4*ray.cj[l],
              1.e6*zcross,ray.sexit[l],ray.temi[l]);
      else
      fprintf(opt_file,"%14.8f%14.8f%13.5e%16.7e%15.7e    %c\n",
              1.e3*ray.zct[l],1.e3*ray.rct[l],1.e-4*ray.cj[l],
              1.e3*zcross,ray.sexit[l],ray.temi[l]);
    }
    fprintf(opt_file,"\n");
  }

}
