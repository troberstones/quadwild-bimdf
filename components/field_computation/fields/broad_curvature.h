/***************************************************************************/
/* Part of the changes in the fork troberstones/quadwild-bimdf, 2026.

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
****************************************************************************/

#ifndef BROAD_CURVATURE_H
#define BROAD_CURVATURE_H

#include <algorithm>
#include <cmath>
#include <map>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Dense>

/// Curvature directions of the broad shape: gathered along the surface within a
/// given distance of each triangle, instead of over a number of rings, which
/// covers less and less of the shape as the triangles get smaller.
class BroadCurvature
{
public:
    typedef Eigen::Vector3d Vec;

    struct Direction
    {
        Vec dir;       ///< unit, in the triangle's plane; the other direction is across it
        double weight; ///< how much the curvature differs between the two directions
        double bend;   ///< the curvature itself (both directions' mean), at the same scale
    };

    BroadCurvature(const std::vector<Vec> &V,const std::vector<Eigen::Vector3i> &F)
    {
        const size_t N=F.size();
        normal.resize(N); centre.resize(N); area.resize(N); side.resize(N);
        edges.reserve(N*3/2+16);
        std::map<std::pair<int,int>,int> index;
        for (size_t f=0;f<N;f++)
        {
            const Vec &A=V[F[f][0]],&B=V[F[f][1]],&C=V[F[f][2]];
            const Vec cross=(B-A).cross(C-A);
            const double len=cross.norm();
            area[f]=len/2;
            normal[f]=len>0?Vec(cross/len):Vec(0,0,1);
            centre[f]=(A+B+C)/3;
            axis.push_back((B-A).norm()>0?Vec((B-A).normalized()):Vec(1,0,0));
            for (int k=0;k<3;k++)
            {
                const int a=F[f][k],b=F[f][(k+1)%3];
                const auto added=index.insert({{std::min(a,b),std::max(a,b)},(int)edges.size()});
                side[f][k]=added.first->second;
                if (added.second)
                {
                    const Vec d=V[b]-V[a];
                    const double l=d.norm();
                    edges.push_back({(int)f,-1,(V[a]+V[b])/2,l>0?Vec(d/l):Vec(1,0,0),0});
                    continue;
                }
                Edge &e=edges[added.first->second];
                if (e.f1>=0) continue; // more than two triangles: the first two count
                e.f1=(int)f;
                const double sine=normal[e.f0].cross(normal[f]).dot(e.dir);
                e.bend=std::atan2(sine,normal[e.f0].dot(normal[f]))*(V[b]-V[a]).norm();
            }
        }
    }

    /// The directions, averaged over the radii. The result does not depend on the
    /// number of threads.
    std::vector<Direction> compute(const std::vector<double> &radii) const
    {
        std::vector<Direction> out(normal.size());
        const size_t num=std::max(1u,std::min(8u,std::thread::hardware_concurrency()));
        std::vector<std::thread> pool;
        for (size_t t=0;t<num;t++)
            pool.emplace_back([&,t]{
                std::vector<int> mark(normal.size(),-1);
                std::vector<int> queue;
                int stamp=0;
                for (size_t f=t;f<normal.size();f+=num)
                    out[f]=average(f,radii,mark,queue,stamp);
            });
        for (std::thread &t:pool) t.join();
        return out;
    }

private:
    struct Edge { int f0,f1; Vec mid,dir; double bend; }; // bend: angle times length

    std::vector<Vec> normal,centre,axis;
    std::vector<double> area;
    std::vector<Eigen::Vector3i> side;
    std::vector<Edge> edges;

    Direction average(size_t f,const std::vector<double> &radii,
                      std::vector<int> &mark,std::vector<int> &queue,int &stamp) const
    {
        const Vec u=axis[f],w=normal[f].cross(u);
        // directions a quarter turn apart are the same: average four times the angle
        double x=0,y=0,bend=0;
        for (double r:radii)
        {
            const Eigen::Matrix2d T=gather((int)f,r,u,w,mark,queue,stamp++);
            // half the difference of the two curvatures, times cos and sin of twice the angle.
            // An edge bends the surface across it, so the sign (a quarter turn) does not matter
            const double c=(T(0,0)-T(1,1))/2,s=T(0,1);
            const double size=std::hypot(c,s);
            const double angle=2*std::atan2(s,c);
            bend+=r*std::fabs(T.trace())/2;
            x+=r*size*std::cos(angle);
            y+=r*size*std::sin(angle);
        }
        const double angle=std::atan2(y,x)/4;
        return {Vec(std::cos(angle)*u+std::sin(angle)*w),std::hypot(x,y)/(double)radii.size(),bend/(double)radii.size()};
    }

    /// The curvature tensor around triangle `f0` in its plane, from the bend of the
    /// edges within `r`, nearer ones more.
    Eigen::Matrix2d gather(int f0,double r,const Vec &u,const Vec &w,
                           std::vector<int> &mark,std::vector<int> &queue,int stamp) const
    {
        const Vec at=centre[f0];
        const double falloff=-2/(r*r),reach=1.2*1.2*r*r;
        Eigen::Matrix2d T=Eigen::Matrix2d::Zero();
        double total=0;
        queue.clear();
        queue.push_back(f0);
        mark[f0]=stamp;
        for (size_t q=0;q<queue.size();q++)
        {
            const int f=queue[q];
            total+=area[f]*std::exp(falloff*(centre[f]-at).squaredNorm());
            for (int k=0;k<3;k++)
            {
                const Edge &e=edges[side[f][k]];
                if (e.f1<0) continue;
                // half from each of the edge's triangles
                const double g=0.5*e.bend*std::exp(falloff*(e.mid-at).squaredNorm());
                const Eigen::Vector2d d(e.dir.dot(u),e.dir.dot(w));
                T+=g*d*d.transpose();
                const int next=e.f0==f?e.f1:e.f0;
                if (mark[next]==stamp||(centre[next]-at).squaredNorm()>reach) continue;
                mark[next]=stamp;
                queue.push_back(next);
            }
        }
        if (total>0) T/=total;
        return T;
    }
};

#endif // BROAD_CURVATURE_H
