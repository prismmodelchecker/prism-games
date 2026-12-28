package io;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.io.File;
import java.util.Arrays;
import java.util.Set;
import java.util.TreeSet;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import explicit.SMG;
import prism.Prism;
import prism.PrismException;

/**
 * Export (to UMB) of games, including their transition rewards, built by the symbolic engines.
 */
public class ExportSymbolicGamesTest
{
	// Transitions from state 2 are not assigned to a player, so belong to player 1
	private static final String MODEL = "smg\n"
			+ "player p1 [a], [b] endplayer\n"
			+ "player p2 m, [c], [d] endplayer\n"
			+ "module m s : [0..3] init 0;\n"
			+ "[a] s=0 -> 0.5:(s'=1) + 0.5:(s'=2); [b] s=0 -> 0.25:(s'=1) + 0.75:(s'=3);\n"
			+ "[c] s=1 -> 0.5:(s'=2) + 0.5:(s'=3); [d] s=1 -> (s'=3); [] s>1 -> (s'=3); endmodule\n";

	@TempDir
	File dir;

	private void checkExport(String rewards, Object... propertiesAndResults) throws PrismException
	{
		File umb = new File(dir, "model.umb");
		Prism prism = ImportTestUtils.createPrism("mtbdd");
		try {
			prism.loadPRISMModel(prism.parseModelString(MODEL + "rewards \"r\" " + rewards + " endrewards\n"));
			prism.exportBuiltModel(umb, new ModelExportOptions(ModelExportFormat.UMB));
		} finally {
			prism.closeDown();
		}
		ImportTestUtils.check("explicit", new UMBImporter(umb), propertiesAndResults);
	}

	@Test
	public void testTransitionRewards() throws PrismException
	{
		// State 1 has value 2 or 3 ([c],[d]) and state 2 has value 1
		checkExport("[a] true : 4; [c] true : 1.5; [d] true : 3; [] s=2 : 1;",
				"<<1>>R{\"r\"}max=? [ F s=3 ]", 4 + 0.5 * 2 + 0.5 * 1,
				"<<1>>R{\"r\"}min=? [ F s=3 ]", 0.25 * 3);
	}

	@Test
	public void testStateActionStateRewards() throws PrismException
	{
		// The same, with some rewards depending on the successor
		checkExport("[a] s'=2 : 8; [c] s'=3 : 3; [d] s'=3 : 1; [d] true : 2; [] s=2 & s'>s : 1;",
				"<<1>>R{\"r\"}max=? [ F s=3 ]", 4 + 0.5 * 2 + 0.5 * 1,
				"<<1>>R{\"r\"}min=? [ F s=3 ]", 0.25 * 3);
	}

	@Test
	public void testActionsOfUnassignedChoices() throws PrismException
	{
		// Action e is not assigned to a player, so belongs to whoever owns the state (player 1 for state 2)
		String model = "smg\n"
				+ "player p1 [a] endplayer\n"
				+ "player p2 [b] endplayer\n"
				+ "module m s : [0..3] init 0;\n"
				+ "[a] s=0 -> (s'=1); [e] s=0 -> (s'=2);\n"
				+ "[b] s=1 -> (s'=2); [e] s=1 -> (s'=3);\n"
				+ "[e] s=2 -> (s'=3); [] s=3 -> (s'=3); endmodule\n";
		File umb = new File(dir, "model.umb");
		Prism prism = ImportTestUtils.createPrism("mtbdd");
		try {
			prism.loadPRISMModel(prism.parseModelString(model));
			prism.exportBuiltModel(umb, new ModelExportOptions(ModelExportFormat.UMB));
		} finally {
			prism.closeDown();
		}
		prism = ImportTestUtils.createPrism("explicit");
		try {
			prism.loadModelFromExplicitFiles(new UMBImporter(umb));
			prism.buildModel();
			SMG<?> smg = (SMG<?>) prism.getBuiltModelExplicit();
			// Action for each player/successor
			Set<String> choices = new TreeSet<>();
			for (int s = 0; s < smg.getNumStates(); s++) {
				for (int i = 0; i < smg.getNumChoices(s); i++) {
					choices.add(smg.getPlayer(s) + ":" + s + "-" + smg.getAction(s, i) + "->" + smg.getSuccessorsIterator(s, i).next());
				}
			}
			assertEquals(new TreeSet<>(Arrays.asList("0:0-a->1", "0:0-e->2", "1:1-b->2", "1:1-e->3", "0:2-e->3", "0:3-->3")), choices);
		} finally {
			prism.closeDown();
		}
	}
}
