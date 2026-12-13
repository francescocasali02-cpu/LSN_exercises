#ifndef Point_h
#define Point_h

#include <cmath>

class Point {

        public:
        Point (double x, double y, double z) {
                x_m = x;
                y_m = y;
                z_m = z;
        };
        Point () {
            x_m = 0;
            y_m = 0;
            z_m = 0;
        };
        ~Point () {};
        //returns coordinate x
        double x_point () {
            return x_m;
        };
        //returns coordinate y
        double y_point () {
            return y_m;
        };
        //returns coordinate z
        double z_point () {
            return z_m;
        };
        //returns the squared modulus
        double modulus_sqr () {
                return x_m*x_m + y_m*y_m + z_m*z_m;
        };
        //returns the modulus
        double modulus () {
                return sqrt(x_m*x_m + y_m*y_m + z_m*z_m);
        };
        //update coordinate x
        void new_x (double x) {
                x_m = x;
        };
        //update coordinate y
        void new_y (double y) {
                y_m = y;
        };
        //update coordinate z
        void new_z (double z) {
                z_m = z;
        };
        //operator: equivalence between two points     
        Point & operator= (const Point & orig) {
               x_m = orig.x_m;
               y_m = orig.y_m;
               z_m = orig.z_m;
               return *this;
        };
        //operator: sum between two points
        Point operator+ (const Point & add) {
                Point sum(x_m + add.x_m, y_m + add.y_m, z_m + add.z_m);
                return sum;
        };
        //operator: +=
        Point & operator+= (const Point & add) {
                x_m += add.x_m;
                y_m += add.y_m;
                z_m += add.z_m;
                return *this;
        };
        //operator: -=
        Point & operator-= (const Point & add) {
                x_m -= add.x_m;
                y_m -= add.y_m;
                z_m -= add.z_m;
                return *this;
        };
        //operator: difference between two points
        Point operator- (const Point & add) {
                Point diff(x_m - add.x_m, y_m - add.y_m, z_m - add.z_m);
                return diff;
        };      
        //operator: moltiplication by a scalar
        Point operator* (double var) {
                Point result(x_m * var, y_m * var, z_m * var);
                return result;
        };
        //operator: dot product between two points
        double operator* (const Point & fattore) {
                double result = x_m * fattore.x_m + y_m * fattore.y_m + z_m * fattore.z_m;
                return result;
        };   

        private:
        double x_m;
        double y_m;
        double z_m;

};

#endif