using UnityEngine;
using System.Collections;
using System.Collections.Generic;

using VectorXD = MathNet.Numerics.LinearAlgebra.Vector<double>;
using MatrixXD = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using DenseVectorXD = MathNet.Numerics.LinearAlgebra.Double.DenseVector;
using DenseMatrixXD = MathNet.Numerics.LinearAlgebra.Double.DenseMatrix;
using System.Data;

/// <summary>
/// Basic physics manager capable of simulating a given ISimulable
/// implementation using diverse integration methods: explicit,
/// implicit, Verlet and semi-implicit.
/// </summary>
public class PhysicsManager : MonoBehaviour 
{
	/// <summary>
	/// Default constructor. Zero all. 
	/// </summary>
	public PhysicsManager()
	{
		Paused = true;
		TimeStep = 0.01f;
		Gravity = new Vector3 (0.0f, -9.81f, 0.0f);
		IntegrationMethod = Integration.Symplectic;
	}

	/// <summary>
	/// Integration method.
	/// </summary>
	public enum Integration
	{
		Symplectic = 1,
        Implicit = 2,
        SymplecticConstraints = 3,
    };

	#region InEditorVariables

	public bool Paused;
	public float TimeStep;
    public Vector3 Gravity;
    public List<GameObject> SimObjects;
    public List<GameObject> Constraints;
    public Integration IntegrationMethod;

    #endregion

    #region OtherVariables

    private List<ISimulable> m_objs;
    private List<IConstraint> m_constraints;
    private int m_numDoFs;
    private int m_numConstraints;

    #endregion

    #region MonoBehaviour

    public void Start()
    {
        //Parse the simulable objects and initialize their state indices
        m_numDoFs = 0;
        m_objs = new List<ISimulable>(SimObjects.Count);

        foreach (GameObject obj in SimObjects)
        {
            ISimulable simobj = obj.GetComponent<ISimulable>();
            if (simobj != null)
            {
                m_objs.Add(simobj);

                // Initialize simulable object
                simobj.Initialize(m_numDoFs, this);

                // Retrieve pos and vel size
                m_numDoFs += simobj.GetNumDoFs();
            }
        }

        //Parse the constraints
        m_numConstraints = 0;
        m_constraints = new List<IConstraint>(Constraints.Count);

        foreach (GameObject obj in Constraints)
        {
            IConstraint constraint = obj.GetComponent<IConstraint>();
            if (constraint != null)
            {
                m_constraints.Add(constraint);

                // Initialize constraint
                constraint.Initialize(m_numConstraints, this);

                // Retrieve the number of constraints
                m_numConstraints += constraint.GetNumConstraints();
            }
        }

    }

    public void Update()
	{
		if (Input.GetKeyUp (KeyCode.P))
			this.Paused = !this.Paused;

    }

    public void FixedUpdate()
    {
        if (this.Paused)
            return; // Not simulating

        // Select integration method
        switch (this.IntegrationMethod)
        {
            case Integration.Symplectic: this.stepSymplectic(); break;
            case Integration.Implicit: this.stepImplicit(); break;
            case Integration.SymplecticConstraints: this.stepSymplecticConstraints(); break;
            default:
                throw new System.Exception("[ERROR] Should never happen!");
        }
    }

    #endregion

    /// <summary>
    /// Performs a simulation step using Symplectic integration.
    /// </summary>
    private void stepSymplectic()
	{
        // TO BE COMPLETED
        /*
        1. sumar Fuerzas
         F = sumatorio fuerzas | T = sumatorio (R*ri)xFi + sumatorio(Tj)
        2. Integrar velocidades
         v = v * (timeStep/masa) * fuerza | w = w + TimeStep*Minv*(T-w x (M*w))
        3. Integrar posicion y rotacion
         deltaX = timeStep * v | theta = timeStep * w
        4. Calcular Rotacion
         R = Rodrigues(theta)*R
        5. Momento inercia
         M = R*M_old*R_transpuesta | Minv = R*M_old_inversa*R_transpuesta
         */
        //
        VectorXD x = new DenseVectorXD(m_numDoFs);
        VectorXD v = new DenseVectorXD(m_numDoFs);
        VectorXD f = new DenseVectorXD(m_numDoFs);
        f.Clear();
        MatrixXD Minv = new DenseMatrixXD(m_numDoFs);
        Minv.Clear();

        foreach (IConstraint constraint in m_constraints)
        {
            constraint.GetForce(f);
        }

        foreach (ISimulable obj in m_objs)
        {
            obj.GetVelocity(v);
            obj.GetForce(f);
            obj.GetMassInverse(Minv);
        }

        v += TimeStep * (Minv * f);
        x = TimeStep * v;

        foreach (ISimulable obj in m_objs)
        {
            obj.AdvanceIncrementalPosition(x);
            obj.SetVelocity(v);
        }
    }

    /// <summary>
    /// Performs a simulation step using Implicit integration.
    /// </summary>
    private void stepImplicit()
    {
        // TO BE COMPLETED
        VectorXD x = new DenseVectorXD(m_numDoFs);
        VectorXD v = new DenseVectorXD(m_numDoFs);
        VectorXD f = new DenseVectorXD(m_numDoFs);
        MatrixXD dFdx = new DenseMatrixXD(m_numDoFs);
        dFdx.Clear();
        MatrixXD dFdv = new DenseMatrixXD(m_numDoFs);
        dFdv.Clear();
        MatrixXD M = new DenseMatrixXD(m_numDoFs);
        M.Clear();

        foreach (IConstraint obj in m_constraints)
        {
            obj.GetForce(f);
            obj.GetForceJacobian(dFdx, dFdv);
        }

        foreach (ISimulable obj in m_objs)
        {
            obj.GetVelocity(v);
            obj.GetForce(f);
            obj.GetForceJacobian(dFdx, dFdv);
            obj.GetMass(M);
        }

        MatrixXD A = M - TimeStep * dFdv - Mathf.Pow(TimeStep, 2) * dFdx;
        VectorXD b = (M - TimeStep * dFdv) * v + TimeStep * f;

        v = A.Solve(b);
        x = TimeStep * v;


        foreach (ISimulable obj in m_objs)
        {
            obj.AdvanceIncrementalPosition(x);
            obj.SetVelocity(v);
        }
    }

    /// <summary>
    /// Performs a simulation step using Symplectic integration with constrained dynamics.
    /// The constraints are treated as implicit
    /// </summary>
    private void stepSymplecticConstraints()
    {
        VectorXD x = new DenseVectorXD(m_numDoFs);
        VectorXD v = new DenseVectorXD(m_numDoFs);
        VectorXD f = new DenseVectorXD(m_numDoFs);
        VectorXD c = new DenseVectorXD(m_numConstraints); 
        VectorXD lambda = new DenseVectorXD(m_numConstraints);

        MatrixXD dCdx = new DenseMatrixXD(m_numConstraints, m_numDoFs);
        dCdx.Clear();
        MatrixXD dFdx = new DenseMatrixXD(m_numDoFs);
        dFdx.Clear();
        MatrixXD dFdv = new DenseMatrixXD(m_numDoFs);
        dFdv.Clear();
        MatrixXD M = new DenseMatrixXD(m_numDoFs);
        M.Clear();
        MatrixXD Minv = new DenseMatrixXD(m_numDoFs);
        Minv.Clear();

        foreach (IConstraint obj in m_constraints)
        {
            obj.GetConstraints(c);
            obj.GetConstraintJacobian(dCdx);
        }

        foreach (ISimulable obj in m_objs)
        {
            obj.GetVelocity(v);
            obj.GetForce(f);
            obj.GetForceJacobian(dFdx, dFdv);
            obj.GetMass(M);
            obj.GetMassInverse(Minv);
        }

        MatrixXD A = dCdx * Minv * dCdx.Transpose();

        VectorXD ec = new DenseVectorXD(m_numDoFs);
        ec = (M - TimeStep * dFdv) * v + TimeStep * f;
        VectorXD b = new DenseVectorXD(m_numDoFs);
        b = dCdx * Minv * ec + c / TimeStep;

        lambda = A.Solve(b);

        v = Minv * ec - Minv * (dCdx.Transpose() * lambda);
        x = TimeStep * v;


        foreach (ISimulable obj in m_objs)
        {
            obj.AdvanceIncrementalPosition(x);
            obj.SetVelocity(v);
        }
    }

}
