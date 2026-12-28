//==============================================================================
//	
//	Copyright (c) 2016-
//	Authors:
//	* Gabriel Santos <gabriel.santos@cs.ox.ac.uk> (University of Oxford)
//	* Dave Parker <david.parker@cs.ox.ac.uk> (University of Oxford)
//	
//------------------------------------------------------------------------------
//	
//	This file is part of PRISM.
//	
//	PRISM is free software; you can redistribute it and/or modify
//	it under the terms of the GNU General Public License as published by
//	the Free Software Foundation; either version 2 of the License, or
//	(at your option) any later version.
//	
//	PRISM is distributed in the hope that it will be useful,
//	but WITHOUT ANY WARRANTY; without even the implied warranty of
//	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//	GNU General Public License for more details.
//	
//	You should have received a copy of the GNU General Public License
//	along with PRISM; if not, write to the Free Software Foundation,
//	Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
//	
//==============================================================================

package symbolic.model;

import java.io.File;
import java.io.FileNotFoundException;
import java.util.Vector;

import io.ModelExportOptions;
import jdd.JDD;
import jdd.JDDNode;
import jdd.JDDVars;
import parser.Values;
import parser.VarList;
import prism.ModelType;
import prism.PlayerInfo;
import prism.PlayerInfoOwner;
import prism.PrismException;
import prism.PrismNotSupportedException;

/**
 * Class for symbolic (BDD-based) representation of an SMG.
 */
public class GamesModel extends NondetModel implements PlayerInfoOwner
{
	/** All DD vars for players */
	private JDDVars allDDPlayerVars;
	
	/** Cube over DD vars for each player (i.e. one-hot encoding) */
	private JDDNode[] ddPlayerCubes;

	/** Player + coalition information */
	protected PlayerInfo playerInfo;

	// Constructor

	public GamesModel(JDDNode trans, JDDNode start, JDDVars allDDRowVars, JDDVars allDDColVars, JDDVars allDDNondetVars, ModelVariablesDD modelVariables,
					   VarList varList, JDDVars[] varDDRowVars, JDDVars[] varDDColVars, JDDVars allDDPlayerVars, JDDNode[] ddPlayerCubes, PlayerInfo playerInfo)
	{
		super(trans, start, allDDRowVars, allDDColVars, allDDNondetVars, modelVariables, varList, varDDRowVars, varDDColVars);
		this.allDDPlayerVars = allDDPlayerVars;
		this.ddPlayerCubes = ddPlayerCubes;
		this.playerInfo = playerInfo;
	}

	// Accessors (for Model)

	@Override
	public ModelType getModelType()
	{
		return ModelType.SMG;
	}

	@Override
	public void clear()
	{
		super.clear();
		allDDPlayerVars.derefAll();
		JDD.DerefArray(ddPlayerCubes, getNumPlayers());
	}

	@Override
	public void findDeadlocks(boolean fix)
	{
		// find deadlocks (they are fixed below)
		super.findDeadlocks(false);
		if (fix && !deadlocks.equals(JDD.ZERO)) {
			// remove deadlocks by adding self-loops to trans, as for MDPs,
			// but with the new choices belonging to player 1 (as in the explicit engine)
			JDDNode loops = JDD.SetVectorElement(JDD.Constant(0), allDDNondetVars, 0, 1);
			loops = JDD.And(JDD.ThereExists(loops, allDDPlayerVars), ddPlayerCubes[0].copy());
			loops = JDD.And(loops, JDD.Identity(allDDRowVars, allDDColVars));
			loops = JDD.And(deadlocks.copy(), loops);
			trans = JDD.Plus(trans, loops.copy());
			if (transInd != null) {
				transInd = JDD.Or(transInd, JDD.ThereExists(loops.copy(), allDDColVars));
			}
			if (transReln != null) {
				transReln = JDD.Or(transReln, JDD.ThereExists(loops.copy(), allDDNondetVars));
			}
			JDD.Deref(loops);
			// update everything that depends on trans (trans01, nondetMask, model statistics)
			filterReachableStates();
		}
	}

	@Override
	public void exportToFile(int exportType, boolean explicit, File file, int precision) throws FileNotFoundException, PrismException
	{
		throw new PrismNotSupportedException("Symbolic engine does not support export of " + getModelType() + "s");
	}

	@Override
	public void exportToFile(File file, ModelExportOptions exportOptions) throws FileNotFoundException, PrismException
	{
		throw new PrismNotSupportedException("Symbolic engine does not support export of " + getModelType() + "s");
	}

	// Accessors (for PlayerInfoOwner)

	@Override
	public PlayerInfo getPlayerInfo()
	{
		return playerInfo;
	}

	// Accessors (for SMG)

	/**
	 * Get the DD variables for encoding players
	 */
	public JDDVars getAllDDPlayerVars()
	{
		return allDDPlayerVars;
	}

	/**
	 * Get a cube over DD vars for each player (i.e. one-hot encoding).
	 */
	public JDDNode getDdPlayerCube(int p)
	{
		return ddPlayerCubes[p];
	}

	/**
	 * Convert to an MDP.
	 */
	public NondetModel toMDP() throws PrismException
	{
		JDDNode transMDP = JDD.SumAbstract(trans.copy(), allDDPlayerVars);
		JDDNode transRewardsMDP[] = new JDDNode[transRewards.length];

		for(int i = 0; i < transRewards.length; i++) {
			transRewardsMDP[i] = JDD.SumAbstract(transRewards[i], allDDPlayerVars);
		}
		
		JDDVars allDDNondetVarsMDP = allDDNondetVars.copy();
		allDDNondetVarsMDP.removeVars(allDDPlayerVars);
		
		NondetModel equivMDP =  new NondetModel(transMDP, start, allDDRowVars, allDDColVars, allDDNondetVarsMDP, modelVariables,
												varList, varDDRowVars, varDDColVars);
		equivMDP.setRewards(stateRewards, transRewardsMDP, rewardStructNames);
		JDDNode transSuccRewardsMDP[] = new JDDNode[transSuccRewards.length];
		for (int i = 0; i < transSuccRewards.length; i++) {
			transSuccRewardsMDP[i] = JDD.SumAbstract(transSuccRewards[i].copy(), allDDPlayerVars);
		}
		equivMDP.setTransSuccRewards(transSuccRewardsMDP);

		equivMDP.setSynchs((Vector<String>)synchs);
	
		equivMDP.setTransInd(transInd);
		equivMDP.setTransSynch(transSynch);
		
		equivMDP.setTransActions(transActions);

		equivMDP.doReachability();
		equivMDP.filterReachableStates();
		
		return equivMDP;
	}
}