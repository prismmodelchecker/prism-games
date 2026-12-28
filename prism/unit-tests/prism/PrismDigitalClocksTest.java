package prism;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertSame;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;

import parser.Values;
import parser.ast.ModulesFile;
import parser.ast.PropertiesFile;

/**
 * Model checking PTAs with the digital clocks method on the Prism API:
 * the translated model is only used during model checking
 * (explicit engine only, so no native code is needed).
 */
public class PrismDigitalClocksTest
{
	private static final String PTA = "pta\n"
			+ "const int T;\n"
			+ "module m l:[0..1] init 0; t:clock; invariant l=0 => t<=T endinvariant [] l=0 & t>=T -> (l'=1); endmodule\n";

	private Prism prism;
	private ModulesFile modulesFile;

	@BeforeEach
	public void loadModel() throws PrismException
	{
		prism = new Prism(new PrismDevNullLog());
		prism.setEngine(Prism.EXPLICIT);
		prism.getSettings().set(PrismSettings.PRISM_PTA_METHOD, "Digital clocks");
		modulesFile = prism.parseModelString(PTA);
		prism.loadPRISMModel(modulesFile);
	}

	@Test
	public void testStateAfterModelChecking() throws PrismException
	{
		setT(2);
		PropertiesFile propertiesFile = prism.parsePropertiesString("Pmax=? [ F<=1 l=1 ]; Pmax=? [ F l=1 ]");
		for (int i = 0; i < 2; i++) {
			assertEquals(i, (Double) prism.modelCheck(propertiesFile, propertiesFile.getPropertyObject(i)).getResult(), 1e-10);
			// Afterwards, everything is about the PTA again
			assertSame(modulesFile, prism.getPRISMModel());
			assertSame(modulesFile, prism.getModelInfo());
			assertSame(modulesFile, prism.getRewardInfo());
			assertEquals(ModelType.PTA, prism.getModelType());
			assertEquals(values(2), prism.getUndefinedModelValues());
			assertFalse(prism.isModelSourceDigitalClocks());
		}
	}

	@Test
	public void testChangeConstantsAfterModelChecking() throws PrismException
	{
		setT(2);
		assertEquals(1.0, check("Pmax=? [ F l=1 ]"), 1e-10);
		// The constant M should use the new value of T, not the one from the previous check
		PropertiesFile propertiesFile = prism.parsePropertiesString("const int M=T-1; Pmax=? [ F<=M l=1 ]");
		setT(1);
		propertiesFile.setSomeUndefinedConstants(new Values());
		assertEquals(0.0, (Double) prism.modelCheck(propertiesFile, propertiesFile.getPropertyObject(0)).getResult(), 1e-10);
	}

	@Test
	public void testTPTG() throws PrismException
	{
		// Digital clocks is the only method for TPTGs, so is used whatever the setting.
		// Player 1 has to wait until time T; player 2 can then go straight to l=2, or via l=3
		prism.getSettings().set(PrismSettings.PRISM_PTA_METHOD, "Stochastic games");
		modulesFile = prism.parseModelString("tptg\n"
				+ "player p1 [a] endplayer\n"
				+ "player p2 m, [b], [c] endplayer\n"
				+ "const int T;\n"
				+ "module m l:[0..3] init 0; t:clock; invariant (l=0 => t<=T) & (l=1 => t<=T) & (l=3 => t<=1) endinvariant\n"
				+ "[a] l=0 & t>=T -> (l'=1); [b] l=1 -> (l'=2); [c] l=1 -> (l'=3)&(t'=0); [] l=3 & t>=1 -> (l'=2); endmodule\n"
				+ "rewards \"time\" true : 1; endrewards\n");
		prism.loadPRISMModel(modulesFile);
		PropertiesFile propertiesFile = prism.parsePropertiesString("const int M=T+1; <<p1>> R{\"time\"}max=? [ F l=2 ]; <<p1>> R{\"time\"}min=? [ F l=2 ]; <<p1>> Pmax=? [ F<=M l=2 ]");
		for (int t = 2; t >= 1; t--) {
			setT(t);
			propertiesFile.setSomeUndefinedConstants(new Values());
			double[] expected = { t, t + 1, 1.0 };
			for (int i = 0; i < expected.length; i++) {
				assertEquals(expected[i], (Double) prism.modelCheck(propertiesFile, propertiesFile.getPropertyObject(i)).getResult(), 1e-6);
				assertSame(modulesFile, prism.getPRISMModel());
				assertEquals(ModelType.TPTG, prism.getModelType());
				assertEquals(values(t), prism.getUndefinedModelValues());
				assertFalse(prism.isModelSourceDigitalClocks());
			}
		}
	}

	private double check(String property) throws PrismException
	{
		PropertiesFile propertiesFile = prism.parsePropertiesString(property);
		return (Double) prism.modelCheck(propertiesFile, propertiesFile.getPropertyObject(0)).getResult();
	}

	private void setT(int t) throws PrismException
	{
		prism.setPRISMModelConstants(values(t));
	}

	private static Values values(int t)
	{
		Values values = new Values();
		values.addValue("T", t);
		return values;
	}
}
