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


#ifndef FOLLOW_FIELD_H
#define FOLLOW_FIELD_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>

/// Turns the quads towards the direction field they were laid out along.
///
/// The quad counts of the patches slant the rows, and smoothing that only makes
/// quads even cannot see it. Each step moves a vertex, over the surface, to where
/// its quads would put it if their edges ran along the field at the length they
/// had, mixed with the average of its neighbours. Connections do not change.
/// A move is refused when it folds a quad, takes the quads off the surface (or
/// the line, for a border or feature), or closes a fold onto itself.
namespace follow_field
{
typedef Eigen::Vector3d Vec;
typedef std::array<int,4> Quad;

inline Vec closestOnSegment(const Vec &p,const Vec &a,const Vec &b)
{
    const Vec d=b-a;
    const double l=d.squaredNorm();
    return l>0?Vec(a+d*std::min(1.0,std::max(0.0,(p-a).dot(d)/l))):a;
}

inline Vec closestOnTriangle(const Vec &p,const Vec &a,const Vec &b,const Vec &c)
{
    const Vec ab=b-a,ac=c-a,ap=p-a;
    const double d1=ab.dot(ap),d2=ac.dot(ap);
    if (d1<=0&&d2<=0) return a;
    const Vec bp=p-b;
    const double d3=ab.dot(bp),d4=ac.dot(bp);
    if (d3>=0&&d4<=d3) return b;
    const Vec cp=p-c;
    const double d5=ab.dot(cp),d6=ac.dot(cp);
    if (d6>=0&&d5<=d6) return c;
    const double va=d3*d6-d5*d4,vb=d5*d2-d1*d6,vc=d1*d4-d3*d2;
    if (vc<=0&&d1>=0&&d3<=0) return closestOnSegment(p,a,b);
    if (vb<=0&&d2>=0&&d6<=0) return closestOnSegment(p,a,c);
    if (va<=0&&d4-d3>=0&&d5-d6>=0) return closestOnSegment(p,b,c);
    const double sum=va+vb+vc;
    if (!(sum>0)) return closestOnSegment(p,a,b);
    return a+ab*(vb/sum)+ac*(vc/sum);
}

/// Finds the nearest of a set of items (triangles or segments).
class Grid
{
public:
    void add(const Vec &lo,const Vec &hi) { boxes.push_back({lo,hi}); }

    void build(double cell)
    {
        size=cell;
        for (size_t i=0;i<boxes.size();i++)
        {
            const Cell a=at(boxes[i].first),b=at(boxes[i].second);
            for (int64_t x=a[0];x<=b[0];x++)
                for (int64_t y=a[1];y<=b[1];y++)
                    for (int64_t z=a[2];z<=b[2];z++)
                        cells[key(x,y,z)].push_back((int)i);
        }
    }

    /// `distance2(i)` is item i's squared distance, or infinity to pass it over.
    /// `item` is a first guess (or -1) and gets the nearest item, -1 if none is near.
    template <class Distance>
    double nearest(const Vec &p,int &item,const Distance &distance2) const
    {
        double best=item>=0?distance2(item):INFINITY;
        if (!(best<INFINITY)) item=-1;
        const Cell c=at(p);
        double wall=INFINITY; // from p to its cell's nearest side
        for (int k=0;k<3;k++)
            wall=std::min({wall,p[k]-c[k]*size,(c[k]+1)*size-p[k]});
        wall=std::max(wall,0.0);
        for (int64_t r=0;r<=8;r++)
        {
            const double from=r==0?0:(r-1)*size+wall;
            if (best<=from*from) break;
            for (int64_t x=-r;x<=r;x++)
                for (int64_t y=-r;y<=r;y++)
                {
                    const bool side=std::abs(x)==r||std::abs(y)==r;
                    for (int64_t z=-r;z<=r;z+=(side||r==0)?1:2*r)
                    {
                        const auto it=cells.find(key(c[0]+x,c[1]+y,c[2]+z));
                        if (it==cells.end()) continue;
                        for (int i:it->second)
                        {
                            const double d=distance2(i);
                            if (d<best) { best=d; item=i; }
                        }
                    }
                }
        }
        return best;
    }

private:
    typedef std::array<int64_t,3> Cell;
    double size=1;
    std::vector<std::pair<Vec,Vec> > boxes;
    std::unordered_map<uint64_t,std::vector<int> > cells;

    Cell at(const Vec &p) const
    {
        return {(int64_t)std::floor(p[0]/size),(int64_t)std::floor(p[1]/size),(int64_t)std::floor(p[2]/size)};
    }
    static uint64_t key(int64_t x,int64_t y,int64_t z)
    {
        const uint64_t mask=(1u<<21)-1;
        return (((uint64_t)x&mask)<<42)|(((uint64_t)y&mask)<<21)|((uint64_t)z&mask);
    }
};

/// The surface, with one direction of the field on each triangle.
struct Surface
{
    std::vector<Vec> pos;
    std::vector<Eigen::Vector3i> tris;
    std::vector<Vec> normal,dir;
    std::vector<std::pair<int,int> > lines; ///< borders and features, as vertex pairs
    Grid grid,lineGrid;

    /// The borders, and `features` given as (triangle, edge).
    void findLines(const std::vector<std::pair<int,int> > &features)
    {
        std::map<std::pair<int,int>,int> uses;
        const auto edge=[&](int t,int k){
            const int a=tris[t][k],b=tris[t][(k+1)%3];
            return std::make_pair(std::min(a,b),std::max(a,b));};
        for (size_t t=0;t<tris.size();t++)
            for (int k=0;k<3;k++) uses[edge((int)t,k)]++;
        for (const auto &f:features) uses[edge(f.first,f.second)]=1;
        for (const auto &e:uses)
            if (e.second==1) lines.push_back(e.first);
    }

    void build()
    {
        double total=0;
        for (const Eigen::Vector3i &t:tris)
        {
            const Vec &a=pos[t[0]],&b=pos[t[1]],&c=pos[t[2]];
            const Vec n=(b-a).cross(c-a);
            total+=n.norm()/2;
            normal.push_back(n.normalized());
            grid.add(a.cwiseMin(b).cwiseMin(c),a.cwiseMax(b).cwiseMax(c));
        }
        const double cell=std::max(1.5*std::sqrt(total/std::max<size_t>(tris.size(),1)),1e-12);
        grid.build(cell);
        for (const auto &l:lines)
            lineGrid.add(pos[l.first].cwiseMin(pos[l.second]),pos[l.first].cwiseMax(pos[l.second]));
        lineGrid.build(cell);
    }

    Vec on(int t,const Vec &p) const { return closestOnTriangle(p,pos[tris[t][0]],pos[tris[t][1]],pos[tris[t][2]]); }
    Vec onLine(int l,const Vec &p) const { return closestOnSegment(p,pos[lines[l].first],pos[lines[l].second]); }

    /// The distance to the surface where it faces the same way as `facing`
    /// (null: any way), so that a thin part's other side does not count.
    double project(const Vec &p,const Vec *facing,int &tri) const
    {
        return std::sqrt(grid.nearest(p,tri,[&](int t){
            return facing&&!(normal[t].dot(*facing)>0.2)?double(INFINITY):(on(t,p)-p).squaredNorm();}));
    }
    double projectLine(const Vec &p,int &line) const
    {
        return std::sqrt(lineGrid.nearest(p,line,[&](int l){return (onLine(l,p)-p).squaredNorm();}));
    }
};

/// Reads the mesh `quadwild` laid out, `<name>.obj`, with its field (`.rosy`) and
/// features (`.sharp`). The patches come on a smoothed copy of it, `layout`, which
/// lies a little inside the surface; the copy only says which side is out.
inline Surface loadField(const std::string &name,const Surface &layout)
{
    Surface S;
    std::ifstream mesh(name+".obj"),field(name+".rosy"),sharp(name+".sharp");
    std::string line,word;
    while (std::getline(mesh,line))
    {
        std::istringstream in(line);
        word.clear();
        in>>word;
        if (word=="v") { Vec p; in>>p[0]>>p[1]>>p[2]; S.pos.push_back(p); }
        if (word=="f")
        {
            Eigen::Vector3i t(0,0,0);
            for (int k=0;k<3;k++) { in>>word; t[k]=std::atoi(word.c_str())-1; }
            S.tris.push_back(t);
        }
    }
    size_t count=0,sides=0;
    field>>count>>sides;
    bool good=field&&count>0&&count==S.tris.size()&&sides==4;
    for (const Eigen::Vector3i &t:S.tris)
        good=good&&t.minCoeff()>=0&&t.maxCoeff()<(int)S.pos.size();
    for (size_t i=0;good&&i<count;i++)
    {
        Vec d;
        good=(bool)(field>>d[0]>>d[1]>>d[2]);
        S.dir.push_back(d);
    }
    if (!good) throw std::runtime_error("follow_field needs the field in '"+name+".obj' and '.rosy'");
    std::vector<std::pair<int,int> > features;
    std::getline(sharp,line); // their number
    while (std::getline(sharp,line))
    {
        int convex,f,e;
        if (std::sscanf(line.c_str(),"%d,%d,%d",&convex,&f,&e)==3&&f>=0&&f<(int)count&&e>=0&&e<3)
            features.push_back({f,e});
    }
    S.findLines(features);
    S.build();
    int near=-1;
    for (size_t i=0;i<count;i++)
    {
        const Eigen::Vector3i &t=S.tris[i];
        layout.project((S.pos[t[0]]+S.pos[t[1]]+S.pos[t[2]])/3,nullptr,near);
        if (near>=0&&layout.normal[near].dot(S.normal[i])<0) S.normal[i]=-S.normal[i];
    }
    return S;
}

class Smoother
{
public:
    /// The quads were made on `layout`; they move over `surface`.
    Smoother(const Surface &surface,const Surface &layout,std::vector<Vec> &positions,const std::vector<Quad> &quads)
        :S(surface),P(positions),F(quads),faces(P.size()),neighbours(P.size()),line(P.size()),
          size(P.size(),0),kind(P.size(),Inside),vertexTri(P.size(),-1),vertexLine(P.size(),-1),
          faceTri(F.size(),-1),fieldTri(F.size(),-1),length(F.size()),along(F.size()),across(F.size()),facing(F.size())
    {
        std::map<std::pair<int,int>,int> edges;
        for (size_t f=0;f<F.size();f++)
            for (int k=0;k<4;k++)
            {
                faces[F[f][k]].push_back((int)f);
                const int a=F[f][k],b=F[f][(k+1)%4];
                edges[{std::min(a,b),std::max(a,b)}]++;
            }
        for (const auto &e:edges)
        {
            const int a=e.first.first,b=e.first.second;
            neighbours[a].push_back(b);
            neighbours[b].push_back(a);
            const double l=(P[a]-P[b]).norm();
            size[a]+=l;
            size[b]+=l;
        }
        for (size_t v=0;v<P.size();v++) size[v]/=std::max<size_t>(neighbours[v].size(),1);
        // vertices and edges on a border or a feature
        std::vector<int> nearLine(P.size(),-1);
        for (size_t v=0;v<P.size();v++)
            if (layout.projectLine(P[v],nearLine[v])<1e-3*size[v]) kind[v]=Fixed;
        for (const auto &e:edges)
        {
            const int a=e.first.first,b=e.first.second;
            if (e.second==1) kind[a]=kind[b]=Fixed;
            if (kind[a]!=Fixed||kind[b]!=Fixed) continue;
            int near=nearLine[a];
            if (e.second==1||layout.projectLine((P[a]+P[b])/2,near)<0.05*(P[a]-P[b]).norm())
            {
                line[a].push_back(b);
                line[b].push_back(a);
            }
        }
        // those free to slide: not an end, a junction or a corner of the line
        for (size_t v=0;v<P.size();v++)
            if (kind[v]==Fixed&&line[v].size()==2&&faces[v].size()<=4&&nearLine[v]>=0&&
                    (P[line[v][0]]-P[v]).normalized().dot((P[line[v][1]]-P[v]).normalized())<-0.7)
                kind[v]=OnLine;
        for (size_t f=0;f<F.size();f++) length[f]=lengths(f);
    }

    /// `weight`: how much the field counts against evenness, 0 to 1.
    void run(double weight,int steps)
    {
        for (int s=0;s<steps;s++)
        {
            for (size_t f=0;f<F.size();f++) aim(f);
            double moved=0;
            for (size_t v=0;v<P.size();v++)
                if (kind[v]!=Fixed) moved+=move((int)v,weight)/size[v];
            if (moved<1e-3*P.size()) break;
        }
    }

private:
    enum Kind { Inside, OnLine, Fixed };

    const Surface &S;
    std::vector<Vec> &P;
    const std::vector<Quad> &F;
    std::vector<std::vector<int> > faces,neighbours,line;
    std::vector<double> size;      ///< the mean length of a vertex's edges
    std::vector<Kind> kind;
    std::vector<int> vertexTri,vertexLine,faceTri,fieldTri; ///< where the last search ended
    std::vector<std::array<double,2> > length;              ///< each quad's, along and across
    std::vector<Vec> along,across,facing;                   ///< where each quad's edges should point

    std::array<double,2> lengths(size_t f) const
    {
        const Quad &q=F[f];
        return {((P[q[1]]-P[q[0]]).norm()+(P[q[2]]-P[q[3]]).norm())/2,
                ((P[q[3]]-P[q[0]]).norm()+(P[q[2]]-P[q[1]]).norm())/2};
    }
    Vec middle(size_t f) const { return (P[F[f][0]]+P[F[f][1]]+P[F[f][2]]+P[F[f][3]])/4; }

    /// The quarter turn of the field nearest to how the quad lies.
    void aim(size_t f)
    {
        const Quad &q=F[f];
        const Vec e0=(P[q[1]]+P[q[2]]-P[q[0]]-P[q[3]]).normalized(),e1=(P[q[2]]+P[q[3]]-P[q[0]]-P[q[1]]).normalized();
        const Vec n=(P[q[2]]-P[q[0]]).cross(P[q[3]]-P[q[1]]).normalized();
        facing[f]=n;
        along[f]=e0;
        across[f]=e1;
        S.project(middle(f),&n,fieldTri[f]);
        if (fieldTri[f]<0) return;
        Vec d=S.dir[fieldTri[f]];
        d-=n*n.dot(d);
        if (!(d.norm()>1e-6)) return;
        d.normalize();
        double best=-INFINITY;
        for (int k=0;k<4;k++)
        {
            const Vec c=n.cross(d);
            const double fit=e0.dot(d)+e1.dot(c);
            if (fit>best) { best=fit; along[f]=d; across[f]=c; }
            d=c;
        }
    }

    /// The least sine of the quad's corners; below 0 it is folded.
    double shape(size_t f) const
    {
        const Quad &q=F[f];
        std::array<Vec,4> n;
        Vec sum(0,0,0);
        for (int k=0;k<4;k++)
        {
            n[k]=(P[q[(k+1)%4]]-P[q[k]]).normalized().cross((P[q[(k+3)%4]]-P[q[k]]).normalized());
            sum+=n[k];
        }
        sum.normalize();
        double least=1;
        for (const Vec &c:n) least=std::min(least,c.dot(sum));
        return least;
    }

    /// The angle the surface turns at the edge from `a` to `b` of quad `f`, -pi to pi.
    double turn(int f,int g,int a,int b) const
    {
        const Vec e=(P[b]-P[a]).normalized();
        const auto normal=[&](int h){
            return Vec(e.cross(middle(h)-(P[a]+P[b])/2));};
        const Vec n=normal(f).normalized(),m=(-normal(g)).normalized();
        return std::atan2(n.cross(m).dot(e),n.dot(m));
    }

    /// Everything a move of `v` must not make worse.
    struct State
    {
        double shape,off,chord;
        std::vector<double> turns;
    };
    void look(int v,const Vec &n,State &s)
    {
        s.shape=1;
        s.off=s.chord=0;
        s.turns.clear();
        for (int f:faces[v])
        {
            s.shape=std::min(s.shape,shape(f));
            s.off=std::max(s.off,S.project(middle(f),&n,faceTri[f]));
        }
        for (int f:faces[v])
            for (int k=0;k<4;k++)
            {
                const int a=F[f][k],b=F[f][(k+1)%4];
                for (int g:faces[a])
                {
                    if (g==f) continue;
                    const Quad &q=F[g];
                    for (int j=0;j<4;j++)
                        if (q[j]==b&&q[(j+1)%4]==a) s.turns.push_back(turn(f,g,a,b));
                }
            }
        if (kind[v]!=OnLine) return;
        int near=vertexLine[v];
        for (int w:line[v])
            for (double t:{0.25,0.5,0.75})
                s.chord=std::max(s.chord,S.projectLine(P[v]+(P[w]-P[v])*t,near));
    }
    static bool worse(const State &was,const State &is,double size)
    {
        if (is.shape<0.3&&is.shape<was.shape) return true;
        if (!(is.off<=0.2*size)&&is.off>was.off) return true;
        if (is.chord>0.15*size&&is.chord>was.chord) return true;
        for (size_t i=0;i<is.turns.size();i++)
        {
            // a fold that closes further, or through itself to the other side
            const double a=std::fabs(was.turns[i]),b=std::fabs(is.turns[i]);
            if (b>2.6&&b>a) return true;
            if (std::fabs(is.turns[i]-was.turns[i])>M_PI) return true;
        }
        return false;
    }
    State before,after;

    double move(int v,double weight)
    {
        Vec even(0,0,0),field(0,0,0),n(0,0,0);
        double sum=0;
        for (int w:neighbours[v])
        {
            const bool next=kind[v]==OnLine&&(w==line[v][0]||w==line[v][1]);
            even+=(next?0.5:1.0)*P[w];
            sum+=next?0.5:1.0;
        }
        even/=sum;
        for (int f:faces[v])
        {
            const Quad &q=F[f];
            const int k=(int)(std::find(q.begin(),q.end(),v)-q.begin());
            field+=P[q[k^1]]+along[f]*((k==1||k==2)?length[f][0]:-length[f][0]);
            field+=P[q[3-k]]+across[f]*(k>=2?length[f][1]:-length[f][1]);
            n+=facing[f];
        }
        field/=2.0*faces[v].size();
        n.normalize();
        const Vec was=P[v];
        Vec step=((1-weight)*even+weight*field-was)*0.5,to;
        const int tri=vertexTri[v],onLine=vertexLine[v];
        if (kind[v]==OnLine)
        {
            // not too near the next vertex: they pile up where lines crowd
            const Vec u=(P[line[v][1]]-P[line[v][0]]).normalized();
            const double s=step.dot(u);
            const double room=std::max(0.0,0.5*((P[line[v][s>0?1:0]]-was).norm()-0.5*size[v]));
            const Vec p=was+u*std::min(room,std::max(-room,s));
            S.projectLine(p,vertexLine[v]);
            if (vertexLine[v]<0) { vertexLine[v]=onLine; return 0; }
            to=S.onLine(vertexLine[v],p);
        }
        else
        {
            const Vec p=was+step-n*n.dot(step);
            S.project(p,&n,vertexTri[v]);
            if (vertexTri[v]<0) return 0;
            to=S.on(vertexTri[v],p);
        }
        // most vertices settle early; the checks are the slow part
        if ((to-was).norm()<2e-3*size[v]) return 0;
        look(v,n,before);
        P[v]=to;
        look(v,n,after);
        if (to.allFinite()&&!worse(before,after,size[v])) return (to-was).norm();
        P[v]=was;
        vertexTri[v]=tri;
        vertexLine[v]=onLine;
        return 0;
    }
};

/// `features` are (face, edge) pairs of `TriM`; `fieldName` as in loadField.
template <class PolyMeshType,class TriMeshType>
void followField(PolyMeshType &PolyM,TriMeshType &TriM,
                 const std::vector<std::pair<size_t,size_t> > &features,
                 const std::string &fieldName,double weight,int steps=100)
{
    typedef typename PolyMeshType::CoordType CoordType;
    typedef typename PolyMeshType::ScalarType ScalarType;
    Surface layout;
    for (size_t i=0;i<TriM.vert.size();i++)
        layout.pos.push_back(Vec(TriM.vert[i].P().X(),TriM.vert[i].P().Y(),TriM.vert[i].P().Z()));
    for (size_t i=0;i<TriM.face.size();i++)
    {
        Eigen::Vector3i t;
        for (int j=0;j<3;j++) t[j]=(int)vcg::tri::Index(TriM,TriM.face[i].V(j));
        layout.tris.push_back(t);
    }
    layout.findLines(std::vector<std::pair<int,int> >(features.begin(),features.end()));
    layout.build();
    const Surface S=loadField(fieldName,layout);

    std::vector<Vec> P;
    for (size_t i=0;i<PolyM.vert.size();i++)
        P.push_back(Vec(PolyM.vert[i].P().X(),PolyM.vert[i].P().Y(),PolyM.vert[i].P().Z()));
    std::vector<Quad> F;
    for (size_t i=0;i<PolyM.face.size();i++)
    {
        if (PolyM.face[i].VN()!=4) throw std::runtime_error("follow_field needs a mesh of quads");
        Quad q;
        for (int j=0;j<4;j++) q[j]=(int)vcg::tri::Index(PolyM,PolyM.face[i].V(j));
        F.push_back(q);
    }
    Smoother(S,layout,P,F).run(weight,steps);
    for (size_t i=0;i<PolyM.vert.size();i++)
        PolyM.vert[i].P()=CoordType((ScalarType)P[i][0],(ScalarType)P[i][1],(ScalarType)P[i][2]);
}
} // namespace follow_field

#endif // FOLLOW_FIELD_H
