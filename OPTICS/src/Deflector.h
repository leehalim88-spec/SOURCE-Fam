//---------------------------------------------------------------------------
#ifndef DeflectorH
#define DeflectorH

class Deflector {

    public:

        Deflector();
        ~Deflector();

        void    Read_Deflector_Data(int i, String line);
        void    Read_Deflection_Functions(int i);
        void    Set_Field_Range_Of_Deflector(double* z1, double* z2);
        void    Set_Deflection_Functions_To_Position
                (int k, double z0[], double d0[]);

        String  Get_FileName();
        String  Get_Title();
        double  Get_zdef();
        double  Get_rsdef();
        double  Get_scadef();
        double  Get_radef();
        int     Get_nd();

        void    Set_FileName(String fname);
        void    Set_zdef(double zd);
        void    Set_rsdef(double rs);
        void    Set_scadef(double sf);

    private:

        String  FileName, Title;
        double  zdef, rsdef, scadef, radef;

        double *zd, *dh[4];
        int     nd;
};
//---------------------------------------------------------------------------
#endif
