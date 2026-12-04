/* Optional double-precision FDM action. Build with the interleaved complex API.
 * No MATLAB callbacks, persistent allocations, fast-math or parallel runtime.
 * Public mutable records are checked on every call before any indexed access.
 * Entry traversal matches fdmStencilEntries: offset-major interior, then CSR.
 */
#include "mex.h"
#include <math.h>
#include <float.h>
#include <string.h>

typedef struct {
    const double *r;
    const mxComplexDouble *z;
    mwSize n;
    int complex;
} Vector;

typedef struct {
    Vector offsets, columns, weights;
    mwSize rows;
} Indexed;

static void invalid(void) {
    mexErrMsgIdAndTxt("mdemat:fdm:InvalidStencil", "Invalid versioned stencil, partition, indices or weights.");
}
static void unsupported(void) {
    mexErrMsgIdAndTxt("mdemat:fdm:NativeUnsupported", "Use MATLAB for this storage type, complex normalization or extreme floating-point range.");
}
static const mxArray *field(const mxArray *s, const char *name) {
    const mxArray *a;
    if (!mxIsStruct(s) || mxGetNumberOfElements(s)!=1) invalid();
    a=mxGetField(s,0,name);
    if (a==NULL) invalid();
    return a;
}
static Vector vector(const mxArray *a) {
    Vector v;
    if (!mxIsDouble(a) || mxIsSparse(a)) unsupported();
    v.n=mxGetNumberOfElements(a); v.complex=mxIsComplex(a);
    v.r=v.complex ? NULL : mxGetDoubles(a);
    v.z=v.complex ? mxGetComplexDoubles(a) : NULL;
    return v;
}
static double realAt(Vector v, mwSize i) { return v.complex ? v.z[i].real : v.r[i]; }
static double imagAt(Vector v, mwSize i) { return v.complex ? v.z[i].imag : 0.0; }
static int nonzeroImaginary(Vector v) {
    mwSize i;
    if (!v.complex) return 0;
    for (i=0;i<v.n;++i) if (v.z[i].imag!=0) return 1;
    return 0;
}
static double scalar(const mxArray *a) {
    Vector v=vector(a);
    if (v.n!=1 || v.complex) unsupported();
    return v.r[0];
}
static int integer(double x) { return isfinite(x) && x==floor(x); }
static mwSize dimension(const mxArray *a) {
    double n=scalar(a);
    if (!integer(n) || n<1 || n>9007199254740992.0) invalid();
    return (mwSize)n;
}
static void budget(double bytes, double maximum) {
    if (!isfinite(bytes) || bytes<0 || bytes>maximum || bytes>9007199254740992.0)
        mexErrMsgIdAndTxt("mdemat:fdm:Capacity", "Requested FDM allocation exceeds maxBytes or exact indexing capacity.");
}
static void finiteVector(Vector v, double *minimum, double *maximum) {
    mwSize i;
    for (i=0;i<v.n;++i) {
        double a=fabs(realAt(v,i)), b=fabs(imagAt(v,i));
        if (!isfinite(a) || !isfinite(b)) invalid();
        if (a>*maximum) *maximum=a;
        if (b>*maximum) *maximum=b;
        if (a>0 && a<*minimum) *minimum=a;
        if (b>0 && b<*minimum) *minimum=b;
    }
}
static Indexed indexed(const mxArray *s, mwSize rows, mwSize source, double maximum,
                       double *smallest, double *largest) {
    Indexed k;
    mwSize i;
    k.rows=rows; k.offsets=vector(field(s,"RowOffsets"));
    k.columns=vector(field(s,"ColumnIds")); k.weights=vector(field(s,"Weights"));
    if (k.offsets.complex || k.columns.complex || k.offsets.n!=rows+1 ||
        k.columns.n!=k.weights.n || k.offsets.r[0]!=1 ||
        k.offsets.r[rows]!=(double)k.weights.n+1) invalid();
    for (i=0;i<k.offsets.n;++i) {
        double o=k.offsets.r[i];
        if (!integer(o) || o<1 || o>(double)k.weights.n+1 ||
            (i>0 && o<=k.offsets.r[i-1])) invalid();
    }
    for (i=0;i<k.columns.n;++i) {
        double c=k.columns.r[i];
        if (!integer(c) || c<1 || c>(double)source) invalid();
    }
    finiteVector(k.weights,smallest,largest);
    budget(24.0*k.weights.n+8.0*((double)rows+1),maximum);
    return k;
}
static void addEntry(double *out, mxComplexDouble *zout, mwSize at,
                     Vector weights, mwSize wi, Vector u, mwSize ui, int conjugate) {
    double wr=realAt(weights,wi), ur=realAt(u,ui);
    if (zout==NULL) { out[at]+=wr*ur; return; }
    {
        double wim=imagAt(weights,wi), uim=imagAt(u,ui);
        if (conjugate) wim=-wim;
        zout[at].real+=wr*ur-wim*uim;
        zout[at].imag+=wr*uim+wim*ur;
    }
}
static void indexedAction(Indexed k, const double *targets, Vector u,
                          mwSize field, mwSize inputRows, mwSize outputRows,
                          int operation, double *out, mxComplexDouble *zout) {
    mwSize row,e;
    for (row=0;row<k.rows;++row) {
        mwSize target=targets==NULL ? row : (mwSize)targets[row]-1;
        mwSize first=(mwSize)k.offsets.r[row]-1, last=(mwSize)k.offsets.r[row+1]-1;
        for (e=first;e<last;++e) {
            mwSize source=(mwSize)k.columns.r[e]-1;
            mwSize oi=operation==0 ? target : source;
            mwSize ii=operation==0 ? source : target;
            addEntry(out,zout,oi+outputRows*field,k.weights,e,u,ii+inputRows*field,operation==2);
        }
    }
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    const mxArray *record,*kernel;
    Vector u, interior, boundaryRows, offsets, weights;
    Indexed entries;
    mwSize source,target,inputRows,outputRows,q,nnz=0,i,j,f;
    double maximum,smallW=DBL_MAX,largeW=0,smallU=DBL_MAX,largeU=0;
    double firstInterior=DBL_MAX,lastInterior=-DBL_MAX;
    char storage[16],operationName[16];
    int uniform,operation,complex;
    unsigned char *visited=NULL;
    double *out=NULL;
    mxComplexDouble *zout=NULL;
    if (nrhs!=4 || nlhs!=1)
        mexErrMsgIdAndTxt("mdemat:fdm:NativeArguments", "Use one output and stencil, U, operation, maxBytes inputs.");
    record=prhs[0];
    if (scalar(field(record,"Version"))!=1) invalid();
    source=dimension(field(record,"SourceSize"));target=dimension(field(record,"TargetSize"));
    (void)field(record,"DerivativeOrder");(void)field(record,"Certificate");
    if (!mxIsChar(field(record,"Storage")) ||
        mxGetString(field(record,"Storage"),storage,sizeof(storage))!=0) unsupported();
    if (mxGetM(field(record,"Storage"))!=1 ||
        mxGetNumberOfElements(field(record,"Storage"))!=strlen(storage)) invalid();
    uniform=strcmp(storage,"uniform")==0;
    if (!uniform && strcmp(storage,"indexed")!=0) invalid();
    if (!mxIsChar(prhs[2]) || mxGetString(prhs[2],operationName,sizeof(operationName))!=0) invalid();
    if (mxGetM(prhs[2])!=1 || mxGetNumberOfElements(prhs[2])!=strlen(operationName)) invalid();
    if (strcmp(operationName,"normal")==0) operation=0;
    else if (strcmp(operationName,"transpose")==0) operation=1;
    else if (strcmp(operationName,"adjoint")==0) operation=2;
    else invalid();
    maximum=scalar(prhs[3]);
    if (isnan(maximum) || maximum<=0)
        mexErrMsgIdAndTxt("mdemat:fdm:Capacity", "maxBytes must be positive and real.");
    kernel=field(record,"Kernel");
    if (uniform) {
        interior=vector(field(kernel,"InteriorRows")); boundaryRows=vector(field(kernel,"BoundaryRows"));
        offsets=vector(field(kernel,"Offsets"));weights=vector(field(kernel,"Weights"));
        if (interior.complex || boundaryRows.complex || offsets.complex || offsets.n!=weights.n ||
            (double)interior.n+boundaryRows.n!=(double)target) invalid();
        for (i=0;i<offsets.n;++i) if (!integer(offsets.r[i])) invalid();
        finiteVector(weights,&smallW,&largeW);
        entries=indexed(field(kernel,"Boundary"),boundaryRows.n,source,maximum,&smallW,&largeW);
        budget(24.0*((double)interior.n*weights.n+entries.weights.n),maximum);
        budget((double)interior.n*weights.n+entries.weights.n,9007199254740992.0);
        nnz=interior.n*weights.n+entries.weights.n;
        /* An empty-RHS portable call may require no partition scratch at
           all. Fall back rather than rejecting its otherwise valid budget. */
        if ((double)target>maximum) unsupported();
        visited=(unsigned char *)mxCalloc(target,sizeof(unsigned char));
        for (i=0;i<target;++i) {
            double row=i<interior.n ? interior.r[i] : boundaryRows.r[i-interior.n];
            if (!integer(row) || row<1 || row>(double)target || visited[(mwSize)row-1]) {
                mxFree(visited);invalid();
            }
            visited[(mwSize)row-1]=1;
            if (i<interior.n) {
                if (row<firstInterior) firstInterior=row;
                if (row>lastInterior) lastInterior=row;
            }
        }
        mxFree(visited);visited=NULL;
        /* Addition by a fixed integer offset is monotone: these bounds
           certify every source index without expanding the Cartesian rows. */
        for (j=0;j<offsets.n && interior.n>0;++j) {
            double first=firstInterior+offsets.r[j],last=lastInterior+offsets.r[j];
            if (!integer(first) || !integer(last) || first<1 || last>(double)source) invalid();
        }
        complex=weights.complex || entries.weights.complex;
    } else {
        entries=indexed(kernel,target,source,maximum,&smallW,&largeW);
        nnz=entries.weights.n;complex=entries.weights.complex;
    }
    u=vector(prhs[1]);
    if (mxGetNumberOfDimensions(prhs[1])!=2) unsupported();
    inputRows=operation==0 ? source : target;outputRows=operation==0 ? target : source;
    if (mxGetM(prhs[1])!=inputRows)
        mexErrMsgIdAndTxt("mdemat:fdm:Shape", "Stencil input has the wrong row count.");
    q=mxGetN(prhs[1]);
    budget(16.0*(double)outputRows*q+64.0*nnz,maximum);
    finiteVector(u,&smallU,&largeU);
    /* Keep MATLAB's extreme-range complex multiplication/reduction behavior.
       Ordinary IEEE products and all partial sums are bounded on this path. */
    if (largeU>0 && largeW>0 &&
        (log(largeW)+log(largeU)+log(2.0*fmax(1.0,(double)nnz))>log(DBL_MAX)-2 ||
         log(smallW)+log(smallU)<log(DBL_MIN)+2)) unsupported();
    complex=complex || u.complex;
    if (nnz==0) complex=u.complex;
    /* A real-valued result may need interleaved-to-real conversion. Reserve
       its possible extra real buffer rather than silently exceeding budget. */
    if (complex && nnz>0 && 24.0*(double)outputRows*q>maximum) unsupported();
    plhs[0]=mxCreateDoubleMatrix(outputRows,q,complex ? mxCOMPLEX : mxREAL);
    if (complex) zout=mxGetComplexDoubles(plhs[0]);else out=mxGetDoubles(plhs[0]);
    for (f=0;f<q;++f) {
        if (uniform) {
            for (j=0;j<weights.n;++j) for (i=0;i<interior.n;++i) {
                mwSize row=(mwSize)interior.r[i]-1,column=(mwSize)(interior.r[i]+offsets.r[j])-1;
                mwSize oi=operation==0 ? row : column,ii=operation==0 ? column : row;
                addEntry(out,zout,oi+outputRows*f,weights,j,u,ii+inputRows*f,operation==2);
            }
            indexedAction(entries,boundaryRows.r,u,f,inputRows,outputRows,operation,out,zout);
        } else indexedAction(entries,NULL,u,f,inputRows,outputRows,operation,out,zout);
    }
    if (complex && nnz>0) {
        mwSize length=outputRows*q;
        for (i=0;i<length;++i) if (zout[i].imag!=0) break;
        if (i==length) {
            /* MATLAB's column assignment can retain complex zero storage
               after cancellation. Keep that exact portable convention. */
            if (nonzeroImaginary(u) || nonzeroImaginary(entries.weights) ||
                (uniform && nonzeroImaginary(weights))) unsupported();
            (void)mxMakeArrayReal(plhs[0]);
        }
    }
}
