using UnityEngine;
using System.Collections;
using System.Collections.Generic;

using VectorXD = MathNet.Numerics.LinearAlgebra.Vector<double>;
using MatrixXD = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using DenseVectorXD = MathNet.Numerics.LinearAlgebra.Double.DenseVector;
using DenseMatrixXD = MathNet.Numerics.LinearAlgebra.Double.DenseMatrix;

/// <summary>
/// Basic point constraint between two rigid bodies.
/// </summary>
public class PointConstraint : MonoBehaviour, IConstraint
{
    /// <summary>
    /// Default constructor. All zero. 
    /// </summary>
    public PointConstraint()
    {
        Manager = null;
    }

    #region EditorVariables

    public float Stiffness;

    public RigidBody bodyA;
    public RigidBody bodyB;

    #endregion

    #region OtherVariables

    int index;
    private PhysicsManager Manager;

    protected Vector3 pointA;
    protected Vector3 pointB;

    #endregion

    #region MonoBehaviour

    // Update is called once per frame
    void Update()
    {
        // Compute the average position
        Vector3 posA = (bodyA != null) ? bodyA.PointLocalToGlobal(pointA) : pointA;
        Vector3 posB = (bodyB != null) ? bodyB.PointLocalToGlobal(pointB) : pointB;
        Vector3 pos = 0.5f * (posA + posB);

        // Apply the position
        Transform xform = GetComponent<Transform>();
        xform.position = pos;
    }

    #endregion

    #region IConstraint

    public void Initialize(int ind, PhysicsManager m)
    {
        index = ind;
        Manager = m;

        // Initialize local positions. We assume that the object is connected to a Sphere mesh.
        Transform xform = GetComponent<Transform>();
        if (xform == null)
        {
            System.Console.WriteLine("[ERROR] Couldn't find any transform to the constraint");
        }
        else
        {
            System.Console.WriteLine("[TRACE] Succesfully found transform connected to the constraint");
        }

        // Initialize kinematics
        Vector3 pos = xform.position;

        // Local positions on objects
        pointA = (bodyA != null) ? bodyA.PointGlobalToLocal(pos) : pos;
        pointB = (bodyB != null) ? bodyB.PointGlobalToLocal(pos) : pos;

    }

    public int GetNumConstraints()
    {
        return 3;
    }

    public void GetConstraints(VectorXD c)
    {
        Vector3 posA = (bodyA != null) ? bodyA.PointLocalToGlobal(pointA) : pointA;
        Vector3 posB = (bodyB != null) ? bodyB.PointLocalToGlobal(pointB) : pointB;

        c[index] = (posA - posB).x;
        c[index + 1] = (posA - posB).y;
        c[index + 2] = (posA - posB).z;
    }

    public void GetConstraintJacobian(MatrixXD dcdx)
    {
        Vector3 posA = (bodyA != null) ? bodyA.PointLocalToGlobal(pointA) : pointA;
        Vector3 posB = (bodyB != null) ? bodyB.PointLocalToGlobal(pointB) : pointB;

        MatrixXD I = MatrixXD.Build.DenseIdentity(3);

        if (bodyA != null) {
            MatrixXD dCdOa = -Utils.Skew(posA - bodyA.m_pos);

            for(int i = 0; i < 3; i++)
            {
                for(int j = 0; j < 3; j++)
                {
                    dcdx[index + i, bodyA.index + j] = I[i, j];
                    dcdx[index + i, bodyA.index + 3 + j] = dCdOa[i, j];
                }
            }
        }

        if (bodyB != null)
        {
            MatrixXD dCdOb = Utils.Skew(posB - bodyB.m_pos);

            for (int i = 0; i < 3; i++)
            {
                for (int j = 0; j < 3; j++)
                {
                    dcdx[index + i, bodyB.index + j] = -I[i, j];
                    dcdx[index + i, bodyB.index + 3 + j] = dCdOb[i, j];
                }
            }
        }
    }

    public void GetForce(VectorXD force)
    {
        Vector3 posA = (bodyA != null) ? bodyA.PointLocalToGlobal(pointA) : pointA;
        Vector3 posB = (bodyB != null) ? bodyB.PointLocalToGlobal(pointB) : pointB;

        // TO BE COMPLETED
        if (bodyA != null)
        {
            //Vector3 forze = -Stiffness * (pointA - pointB);
            Vector3 forze = -Stiffness * (posA - posB);
            force[bodyA.index] += forze.x;
            force[bodyA.index + 1] += forze.y;
            force[bodyA.index + 2] += forze.z;

            Vector3 torque = -Stiffness * Vector3.Cross(posA - bodyA.m_pos, posA - posB);
            //Vector3 torque = -Stiffness * Vector3.Cross(bodyA.m_pos - posA, forze);
            force[bodyA.index + 3] += torque.x;
            force[bodyA.index + 4] += torque.y;        
            force[bodyA.index + 5] += torque.z;
        }

        if(bodyB != null)
        {
            //Vector3 forze = -Stiffness * (pointB - pointA);
            Vector3 forze = -Stiffness * (posB - posA);
            force[bodyB.index] += forze.x;
            force[bodyB.index + 1] += forze.y;
            force[bodyB.index + 2] += forze.z;

            Vector3 torque = -Stiffness * Vector3.Cross(posB - bodyB.m_pos, posB - posA);
            //Vector3 torque = -Stiffness * Vector3.Cross(bodyB.m_pos - posB, forze);
            force[bodyB.index + 3] += torque.x;
            force[bodyB.index + 4] += torque.y;
            force[bodyB.index + 5] += torque.z;
        }
        
        //force[xA] = -k * c[xA];
        //force[xB] = -force[xA];
        //torque[xA + 1] = (RA * rA) * force[xA];
        //torque[xB + 1] = (RB * rB) * force[xB];
    }

    public void GetForceJacobian(MatrixXD dFdx, MatrixXD dFdv)
    {
        // TO BE COMPLETED
        Vector3 posA = (bodyA != null) ? bodyA.PointLocalToGlobal(pointA) : pointA;
        Vector3 posB = (bodyB != null) ? bodyB.PointLocalToGlobal(pointB) : pointB;

        MatrixXD I = MatrixXD.Build.DenseIdentity(3);

        if (bodyA != null)
        {
            MatrixXD dFadXa = -Stiffness * I;
            MatrixXD dFadOa = Stiffness * Utils.Skew(posA - bodyA.m_pos);
            MatrixXD dTadXa = -Stiffness * Utils.Skew(posA - bodyA.m_pos);
            MatrixXD dTadOa = Stiffness * Utils.Skew(posA - bodyA.m_pos) * Utils.Skew(posA - bodyA.m_pos);


            //Asignacion Valores
            for (int i = 0; i < 3; i++)
            {
                for (int j = 0; j < 3; j++)
                {
                    //dFdx
                    dFdx[bodyA.index + i, bodyA.index + j] += dFadXa[i, j];
                    dFdx[bodyA.index + i, bodyA.index + 3 + j] += dFadOa[i, j];
                    dFdx[bodyA.index + 3 + i, bodyA.index + j] += dTadXa[i, j];
                    dFdx[bodyA.index + 3 + i, bodyA.index + 3 + j] += dTadOa[i, j];
                }
            }

        }

        if (bodyB != null)
        {
            MatrixXD dFbdXb = -Stiffness * I;
            MatrixXD dFbdOb = Stiffness * Utils.Skew(posB- bodyB.m_pos);
            MatrixXD dTbdXb = -Stiffness * Utils.Skew(posB - bodyB.m_pos);
            MatrixXD dTbdOb = Stiffness * Utils.Skew(posB - bodyB.m_pos) * Utils.Skew(posB - bodyB.m_pos);


            //Asignacion Valores
            for (int i = 0; i < 3; i++)
            {
                for (int j = 0; j < 3; j++)
                {
                    //dFdx
                    dFdx[bodyB.index + i, bodyB.index + j] += dFbdXb[i, j];
                    dFdx[bodyB.index + i, bodyB.index + 3 + j] += dFbdOb[i, j];
                    dFdx[bodyB.index + 3 + i, bodyB.index + j] += dTbdXb[i, j];
                    dFdx[bodyB.index + 3 + i, bodyB.index + 3 + j] += dTbdOb[i, j];
                }
            }

        }

        if (bodyA != null && bodyB != null)
        {
            MatrixXD dFadXb = Stiffness * I;

            MatrixXD dFadOb = -Stiffness * Utils.Skew(posB - bodyB.m_pos);
            MatrixXD dFbdOa = -Stiffness * Utils.Skew(posA - bodyA.m_pos);

            MatrixXD dTadXb = Stiffness * Utils.Skew(posA - bodyA.m_pos);
            MatrixXD dTbdXa = Stiffness * Utils.Skew(posB - bodyB.m_pos);

            MatrixXD dTadOb = -Stiffness * Utils.Skew(posA - bodyA.m_pos) * Utils.Skew(posB - bodyB.m_pos);
            MatrixXD dTbdOa = -Stiffness * Utils.Skew(posB - bodyB.m_pos) * Utils.Skew(posA - bodyA.m_pos);


            //Asignacion Valores
            for (int i = 0; i < 3; i++)
            {
                for (int j = 0; j < 3; j++)
                {
                    //dFdx
                    dFdx[bodyA.index + i, bodyB.index + j] += dFadXb[i, j];
                    dFdx[bodyB.index + i, bodyA.index + j] += dFadXb[i, j];


                    dFdx[bodyA.index + i, bodyB.index + 3 + j] += dFadOb[i, j];
                    dFdx[bodyB.index + i, bodyA.index + 3 + j] += dFbdOa[i, j];


                    dFdx[bodyA.index + 3 + i, bodyB.index + j] += dTadXb[i, j];
                    dFdx[bodyB.index + 3 + i, bodyA.index + j] += dTbdXa[i, j];

                    dFdx[bodyA.index + 3 + i, bodyB.index + 3 + j] += dTadOb[i, j];
                    dFdx[bodyB.index + 3 + i, bodyA.index + 3 + j] += dTbdOa[i, j];
                }
            }

        }
    }

    #endregion

}
